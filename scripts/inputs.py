#!/usr/bin/env python3
"""Manage the input files in data/ (see README.md and docs/MAINTAINERS.md).

The inputs come in parts. Each part has its own manifest and its own bundle:

    core    required   data/INPUTS_MANIFEST.core.tsv    tgrn-paper-code-data-core-<id>.tar.gz
    scrna   optional   data/INPUTS_MANIFEST.scrna.tsv   tgrn-paper-code-data-scrna-<id>.tar.gz

    python3 scripts/inputs.py id [PART ...]          # print the bundle id and the bundle name of each part
    python3 scripts/inputs.py check [PART ...] [--quick]
                                                     # verify data/ against the manifest of each part
    python3 scripts/inputs.py deploy [PART | BUNDLE ...] [--url BASE]
                                                     # fill data/ from bundle files, bundles/, or a download
    python3 scripts/inputs.py link [PART ...]        # developers: fill data/ with hard links to the sources
    python3 scripts/inputs.py pack [PART ...] [--out DIR] [--force]
                                                     # developers: write the bundle of each part from the sources
    python3 scripts/inputs.py manifest [PART ...] [--rehash]
                                                     # developers: write the manifests from the provenance table

With no PART, a command works on all parts. deploy with no argument deploys each bundle that is in
bundles/, and downloads the core bundle if it is not there and a base URL is set. It downloads an
optional part only when the part is named.

The manifests (path, size, sha256) are tracked by git. The bundle id of a part is the first 8 hex
digits of the sha256 of its manifest. The first member of a bundle is the manifest of its part, then
data/BUNDLE.<part>.json, then every input of the part at its repo path. The developer commands read
data/PROVENANCE.local.tsv (path, part, source, note), which maps each repo path to its part and to
its source on this machine and is not tracked.

Standard library only (Python 3.12 or later), so it runs before the uv environment exists.
"""
from __future__ import annotations

import argparse
import csv
import errno
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import zlib
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

#: The parts, in deploy order. The value is True for an optional part.
PARTS = {"core": False, "scrna": True}
BUNDLE_PREFIX = "tgrn-paper-code-data-"
PROVENANCE_PATH = "data/PROVENANCE.local.tsv"
PROVENANCE_EXAMPLE_PATH = "data/PROVENANCE.example.tsv"
PROVENANCE_COLUMNS = ["path", "part", "source", "note"]
URL_VAR = "TGRN_PAPER_DATA_URL"
MANIFEST_COLUMNS = ["path", "size", "sha256"]
CHUNK = 1 << 20


def manifest_path(part: str) -> str:
    return f"data/INPUTS_MANIFEST.{part}.tsv"


def bundle_info_path(part: str) -> str:
    return f"data/BUNDLE.{part}.json"


# Files in data/ that belong to the tooling, not to the inputs.
TOOL_FILES = ({PROVENANCE_PATH, PROVENANCE_EXAMPLE_PATH} | {manifest_path(p) for p in PARTS}
              | {bundle_info_path(p) for p in PARTS})


class InputsError(Exception):
    """A problem that stops a command. Nothing in data/ has been changed when it is raised."""


@dataclass(frozen=True)
class Row:
    path: str
    size: int
    sha256: str


@dataclass(frozen=True)
class Repo:
    root: Path

    def at(self, rel: str) -> Path:
        return self.root / rel

    def manifest(self, part: str) -> Path:
        return self.at(manifest_path(part))

    def bundle_id(self, part: str) -> str:
        return sha256_file(self.manifest(part))[:8]

    def bundle_name(self, part: str) -> str:
        return f"{BUNDLE_PREFIX}{part}-{self.bundle_id(part)}.tar.gz"


# ---------------------------------------------------------------- helpers

def sha256_file(path: Path) -> str:
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


class HashingReader:
    """File wrapper that hashes what it reads (pack streams each source once)."""

    def __init__(self, f):
        self.f, self.h, self.n = f, hashlib.sha256(), 0

    def read(self, size: int = -1) -> bytes:
        b = self.f.read(size)
        self.h.update(b)
        self.n += len(b)
        return b


def check_input_path(path: str) -> str:
    """A manifest path must be a plain relative path under data/ and not a tooling file."""
    p = PurePosixPath(path)
    if (p.is_absolute() or ".." in p.parts or len(p.parts) < 2 or p.parts[0] != "data"
            or str(p) != path or path in TOOL_FILES or path.endswith(".part")):
        raise InputsError(f"bad input path {path!r}: it must be data/<relative path>")
    return path


def check_parts(names: list[str] | None) -> list[str]:
    """The parts named on the command line, in PARTS order. No name means all parts."""
    if not names:
        return list(PARTS)
    unknown = [n for n in names if n not in PARTS]
    if unknown:
        raise InputsError(f"unknown part {unknown[0]!r}: the parts are {', '.join(PARTS)}")
    return [p for p in PARTS if p in names]


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_manifest(repo: Repo, part: str) -> list[Row]:
    if not repo.manifest(part).is_file():
        raise InputsError(f"no {manifest_path(part)}")
    rows = [Row(check_input_path(r["path"]), int(r["size"]), r["sha256"]) for r in read_tsv(repo.manifest(part))]
    if len({r.path for r in rows}) != len(rows):
        raise InputsError(f"{manifest_path(part)} lists a path twice")
    return rows


def read_manifests(repo: Repo) -> dict[str, list[Row]]:
    """The manifest of every part. A path must be in one part only."""
    out = {part: read_manifest(repo, part) for part in PARTS}
    seen: dict[str, str] = {}
    for part, rows in out.items():
        for r in rows:
            if r.path in seen:
                raise InputsError(f"{r.path} is in the manifests of two parts: {seen[r.path]} and {part}")
            seen[r.path] = part
    return out


def read_provenance(repo: Repo) -> dict[str, tuple[Path, str]]:
    """path -> (source, part)."""
    p = repo.at(PROVENANCE_PATH)
    if not p.is_file():
        raise InputsError(f"no {PROVENANCE_PATH}: copy {PROVENANCE_EXAMPLE_PATH} and set the sources")
    rows = read_tsv(p)
    if rows and "part" not in rows[0]:
        raise InputsError(f"{PROVENANCE_PATH} has no part column: the columns are {', '.join(PROVENANCE_COLUMNS)}")
    out: dict[str, tuple[Path, str]] = {}
    for r in rows:
        path = check_input_path(r["path"])
        if path in out:
            raise InputsError(f"{PROVENANCE_PATH} lists {path} twice")
        if r["part"] not in PARTS:
            raise InputsError(f"{PROVENANCE_PATH}: {path} has the unknown part {r['part']!r}")
        out[path] = (Path(r["source"]).expanduser(), r["part"])
    return out


def sources_for(repo: Repo, rows: list[Row]) -> list[tuple[Row, Path]]:
    """Source of each manifest row, with a cheap existence and size check (no hashing)."""
    prov = read_provenance(repo)
    out, bad = [], []
    for r in rows:
        src = prov.get(r.path, (None, None))[0]
        if src is None:
            bad.append(f"no source in {PROVENANCE_PATH}: {r.path}")
        elif not src.is_file():
            bad.append(f"source missing: {r.path} ({src})")
        elif src.stat().st_size != r.size:
            bad.append(f"source size changed: {r.path} ({src})")
        else:
            out.append((r, src))
    if bad:
        raise InputsError("\n".join(bad) + f"\n{len(bad)} problem(s); nothing changed")
    return out


def env_value(repo: Repo, key: str) -> str:
    """Value from the environment, else from the repo's .env file (KEY=VALUE lines)."""
    if os.environ.get(key):
        return os.environ[key]
    env = repo.at(".env")
    if env.is_file():
        for line in env.read_text().splitlines():
            k, sep, v = line.strip().partition("=")
            if sep and k.strip() == key:
                return v.strip().strip("\"'")
    return ""


def git_commit(repo: Repo) -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=repo.root, capture_output=True, text=True)
        return r.stdout.strip()
    except OSError:
        return ""


def replace_into_place(tmp: Path, dest: Path) -> None:
    """Rename tmp over dest. Never write into dest itself: dest may be a hard link to a source."""
    os.replace(tmp, dest)


# ---------------------------------------------------------------- commands

def cmd_id(repo: Repo, args) -> int:
    read_manifests(repo)
    for part in check_parts(args.parts):
        kind = "optional" if PARTS[part] else "required"
        print(f"{part}: bundle id {repo.bundle_id(part)}, bundle name {repo.bundle_name(part)} ({kind})")
    return 0


def problems(repo: Repo, rows: list[Row], quick: bool) -> list[str]:
    bad = []
    for r in rows:
        p = repo.at(r.path)
        if not p.is_file():
            bad.append(f"missing {r.path}")
        elif p.stat().st_size != r.size:
            bad.append(f"wrong size {r.path}")
        elif not quick and sha256_file(p) != r.sha256:
            bad.append(f"changed {r.path}")
    return bad


def cmd_check(repo: Repo, args) -> int:
    manifests = read_manifests(repo)
    what = "size" if args.quick else "size and sha256"
    failed = False
    for part in check_parts(args.parts):
        rows = manifests[part]
        bad = problems(repo, rows, args.quick)
        tag = f"bundle {repo.bundle_id(part)}"
        if rows and all(not repo.at(r.path).exists() for r in rows):
            if PARTS[part]:
                print(f"{part}: missing, not deployed ({len(rows)} file(s), {tag}). "
                      f"This part is optional. To add it, deploy the {part} bundle")
            else:
                print(f"{part}: missing, not deployed ({len(rows)} file(s), {tag}). Deploy the {part} bundle")
                failed = True
            continue
        for line in bad:
            print(line)
        if bad:
            print(f"{part}: {len(bad)} problem(s) in {len(rows)} file(s) ({tag})")
            failed = True
        else:
            print(f"{part}: all {len(rows)} file(s) match {manifest_path(part)} by {what} ({tag})")
    known = {r.path for rows in manifests.values() for r in rows} | TOOL_FILES
    extra = sorted(rel for p in repo.at("data").rglob("*")
                   if p.is_file() and (rel := p.relative_to(repo.root).as_posix()) not in known)
    for rel in extra:
        print(f"note: not in a manifest {rel}")
    return 1 if failed else 0


def cmd_manifest(repo: Repo, args) -> int:
    prov = read_provenance(repo)
    parts = check_parts(args.parts)
    out: dict[str, list[Row]] = {}
    counts, missing = {}, []
    for part in parts:
        old = {r.path: r for r in read_manifest(repo, part)} if repo.manifest(part).is_file() else {}
        rows, hashed, kept = [], 0, 0
        for path, (src, p) in sorted(prov.items()):
            if p != part:
                continue
            if not src.is_file():
                missing.append(f"source missing: {path} ({src})")
                continue
            size = src.stat().st_size
            o = old.get(path)
            if o is not None and o.size == size and not args.rehash:
                rows.append(o)  # same size: keep the hash. link and pack still verify every source.
                kept += 1
            else:
                rows.append(Row(path, size, sha256_file(src)))
                hashed += 1
        out[part], counts[part] = rows, (hashed, kept)
    if missing:
        raise InputsError("\n".join(missing) + f"\n{len(missing)} problem(s); no manifest written")
    for part, rows in out.items():
        dest = repo.manifest(part)
        tmp = dest.with_name(dest.name + ".part")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        with open(tmp, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(MANIFEST_COLUMNS)
            for r in rows:
                w.writerow([r.path, r.size, r.sha256])
        os.replace(tmp, dest)
        hashed, kept = counts[part]
        print(f"{part}: wrote {len(rows)} file(s) to {manifest_path(part)}: {hashed} hashed, {kept} kept "
              f"(bundle {repo.bundle_id(part)})")
    return 0


def cmd_link(repo: Repo, args) -> int:
    manifests = read_manifests(repo)
    rows = [r for part in check_parts(args.parts) for r in manifests[part]]
    pairs = sources_for(repo, rows)
    todo, already = [], 0
    for r, src in pairs:
        dest = repo.at(r.path)
        if dest.exists() and os.path.samestat(os.stat(dest), os.stat(src)):
            already += 1  # already a hard link to this source
        else:
            todo.append((r, src))
    bad = [f"source changed: {r.path} ({src})" for r, src in todo if sha256_file(src) != r.sha256]
    if bad:
        raise InputsError("\n".join(bad) + f"\n{len(bad)} problem(s); nothing changed")
    linked, copied = 0, []
    for r, src in todo:
        dest = repo.at(r.path)
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".part")
        tmp.unlink(missing_ok=True)
        try:
            os.link(src, tmp)
            linked += 1
        except OSError as e:
            if e.errno != errno.EXDEV:
                raise
            shutil.copy2(src, tmp)  # different file system: a hard link is not possible
            copied.append(r.path)
        replace_into_place(tmp, dest)
    for path in copied:
        print(f"copied, not linked (cross-device): {path}")
    print(f"linked {linked}, copied {len(copied)}, already linked {already}")
    if already:
        print("files already linked were not hashed again: run check to verify them")
    return 0


def _add_bytes(tar: tarfile.TarFile, name: str, data: bytes) -> None:
    ti = tarfile.TarInfo(name)
    ti.size, ti.mtime, ti.mode = len(data), int(time.time()), 0o644
    tar.addfile(ti, io.BytesIO(data))


def pack_part(repo: Repo, part: str, rows: list[Row], out_dir: Path, force: bool) -> None:
    name = repo.bundle_name(part)
    out = out_dir / name
    if out.exists() and not force:
        print(f"{part}: {out} is already there (same id, same files). Use --force to write it again.")
        return
    pairs = sources_for(repo, rows)
    info = json.dumps({
        "part": part, "id": repo.bundle_id(part), "name": name, "made": time.strftime("%Y-%m-%d %H:%M:%S"),
        "commit": git_commit(repo), "files": len(rows), "bytes": sum(r.size for r in rows),
    }, indent=2).encode() + b"\n"
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(name + ".part")
    try:
        with tarfile.open(tmp, "w:gz", compresslevel=6, format=tarfile.PAX_FORMAT) as tar:
            _add_bytes(tar, manifest_path(part), repo.manifest(part).read_bytes())
            _add_bytes(tar, bundle_info_path(part), info)
            for r, src in pairs:
                ti = tarfile.TarInfo(r.path)
                ti.size, ti.mtime, ti.mode = r.size, int(src.stat().st_mtime), 0o644
                with open(src, "rb") as f:
                    rd = HashingReader(f)
                    tar.addfile(ti, rd)  # streams the source into the archive and hashes it on the way
                if rd.h.hexdigest() != r.sha256:
                    raise InputsError(f"source changed: {r.path} ({src}); no {part} bundle written")
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    tmp.replace(out)
    print(f"{part}: bundle {repo.bundle_id(part)}: {out} ({len(rows)} file(s), {out.stat().st_size} bytes)")


def cmd_pack(repo: Repo, args) -> int:
    manifests = read_manifests(repo)
    out_dir = Path(args.out).resolve() if args.out else repo.at("bundles")
    for part in check_parts(args.parts):
        pack_part(repo, part, manifests[part], out_dir, args.force)
    return 0


def _copy_hashing(src, dest: Path) -> tuple[str, int]:
    h, n = hashlib.sha256(), 0
    with open(dest, "wb") as f:
        while b := src.read(CHUNK):
            h.update(b)
            n += len(b)
            f.write(b)
    return h.hexdigest(), n


@dataclass
class Staged:
    """A bundle that is unpacked and verified: its files wait as <path>.part files."""
    part: str
    files: dict[str, Path]
    info: bytes | None
    where: str

    def discard(self) -> None:
        for p in self.files.values():
            p.unlink(missing_ok=True)

    def place(self, repo: Repo) -> None:
        for path, tmp in self.files.items():
            replace_into_place(tmp, repo.at(path))
        if self.info is not None:
            repo.at(bundle_info_path(self.part)).write_bytes(self.info)


def stage_bundle(repo: Repo, manifests: dict[str, list[Row]], stream, where: str,
                 expect: str | None, done: set[str]) -> Staged:
    """Stream a bundle into data/. Each file goes to <path>.part and is checked against the manifest
    of its part. Nothing is renamed into place here. On failure, the .part files are deleted."""
    by_manifest = {manifest_path(p): p for p in PARTS}
    staged = Staged("", {}, None, where)
    try:
        with tarfile.open(fileobj=stream, mode="r|gz") as tar:
            first = tar.next()
            if first is None or first.name not in by_manifest or not first.isfile():
                raise InputsError(f"{where}: not an input bundle (the first member is not a part manifest)")
            part = staged.part = by_manifest[first.name]
            if expect is not None and part != expect:
                raise InputsError(f"{where}: this is the {part} bundle, not the {expect} bundle")
            if part in done:
                raise InputsError(f"{where}: a second {part} bundle")
            got, want = tar.extractfile(first).read(), repo.manifest(part).read_bytes()
            if got != want:
                raise InputsError(f"{where}: the {part} bundle is {hashlib.sha256(got).hexdigest()[:8]}, "
                                  f"this commit needs {repo.bundle_id(part)}")
            rows = {r.path: r for r in manifests[part]}
            while (m := tar.next()) is not None:  # not `for m in tar`: that restarts at the first member
                if m.name == bundle_info_path(part) and m.isfile() and staged.info is None:
                    staged.info = tar.extractfile(m).read()
                    continue
                r = rows.get(m.name)
                if r is None or not m.isfile() or m.name in staged.files:
                    raise InputsError(f"unexpected member in the {part} bundle: {m.name}")
                dest = repo.at(r.path)
                dest.parent.mkdir(parents=True, exist_ok=True)
                tmp = staged.files[r.path] = dest.with_name(dest.name + ".part")
                digest, n = _copy_hashing(tar.extractfile(m), tmp)
                if n != r.size or digest != r.sha256:
                    raise InputsError(f"file in the {part} bundle does not match the manifest: {r.path}")
                os.utime(tmp, (m.mtime, m.mtime))
        missing = sorted(rows.keys() - staged.files.keys())
        if missing:
            raise InputsError(f"missing in the {part} bundle:\n  " + "\n  ".join(missing))
    except BaseException:
        staged.discard()
        raise
    return staged


def cmd_deploy(repo: Repo, args) -> int:
    manifests = read_manifests(repo)
    base = args.url or env_value(repo, URL_VAR)
    plan: list[tuple[str, str | None]] = []  # (local path or URL, expected part)
    notes = []

    def find(part: str) -> str | None:
        local = repo.at("bundles") / repo.bundle_name(part)
        if local.is_file():
            return str(local)
        return f"{base.rstrip('/')}/{repo.bundle_name(part)}" if base else None

    if not args.targets:
        for part, optional in PARTS.items():
            local = repo.at("bundles") / repo.bundle_name(part)
            if local.is_file():
                plan.append((str(local), part))
            elif not optional and base:
                plan.append((find(part), part))
            elif optional:
                notes.append(f"note: no bundles/{repo.bundle_name(part)}. The {part} part is optional. "
                             f"To get it, run: python3 scripts/inputs.py deploy {part}")
            else:
                notes.append(f"note: no bundles/{repo.bundle_name(part)} and no base URL: the {part} part "
                             f"is not deployed")
        if not plan:
            raise InputsError(f"no bundle in bundles/ and no base URL (set {URL_VAR} or pass --url); "
                              f"nothing changed")
    else:
        for t in args.targets:
            if t in PARTS:
                where = find(t)
                if where is None:
                    raise InputsError(f"no bundles/{repo.bundle_name(t)} and no base URL "
                                      f"(set {URL_VAR} or pass --url); nothing changed")
                plan.append((where, t))
            elif Path(t).is_file():
                plan.append((str(Path(t).resolve()), None))
            else:
                raise InputsError(f"{t!r} is not a part ({', '.join(PARTS)}) and not a bundle file; nothing changed")

    staged: list[Staged] = []
    try:
        for where, expect in plan:
            if "://" in where:
                print(f"downloading {where}", flush=True)
                stream = urllib.request.urlopen(where)
            else:
                stream = open(where, "rb")
            with stream:
                staged.append(stage_bundle(repo, manifests, stream, where, expect, {s.part for s in staged}))
    except BaseException as e:
        for s in staged:
            s.discard()
        if isinstance(e, (OSError, tarfile.TarError, EOFError, zlib.error)):
            raise InputsError(f"deploy failed: {e}; nothing changed") from e
        if isinstance(e, InputsError):
            raise InputsError(f"{e}\nnothing changed") from e
        raise
    for s in staged:  # every file of every bundle is verified: now put them in place
        s.place(repo)
    failed = False
    for s in staged:
        bad = problems(repo, manifests[s.part], quick=True)  # every file was hashed while it was unpacked
        for line in bad:
            print(line)
        if bad:
            print(f"{s.part}: {len(bad)} problem(s) after deploying")
            failed = True
        else:
            print(f"{s.part}: bundle {repo.bundle_id(s.part)}: {len(s.files)} file(s) verified "
                  f"(size and sha256) and placed in data/ from {s.where}")
    for line in notes:
        print(line)
    return 1 if failed else 0


# ---------------------------------------------------------------- CLI

def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="inputs.py", description="Manage the input files in data/.")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")
    parts_help = f"part ({', '.join(PARTS)}); default: all parts"
    i = sub.add_parser("id", help="print the bundle id and the bundle name of each part")
    i.add_argument("parts", nargs="*", metavar="PART", help=parts_help)
    i.set_defaults(func=cmd_id)
    c = sub.add_parser("check", help="verify data/ against the manifest of each part")
    c.add_argument("parts", nargs="*", metavar="PART", help=parts_help)
    c.add_argument("--quick", action="store_true", help="check sizes only (no hashing)")
    c.set_defaults(func=cmd_check)
    d = sub.add_parser("deploy", help="fill data/ from bundles (files, bundles/, or a download)")
    d.add_argument("targets", nargs="*", metavar="PART|BUNDLE",
                   help="a part (bundles/<name>, else a download) or a bundle file. Default: each bundle in "
                        "bundles/, and a download of the core bundle if it is not there")
    d.add_argument("--url", help=f"base URL of the bundles (default: {URL_VAR} from the environment or .env)")
    d.set_defaults(func=cmd_deploy)
    k = sub.add_parser("link", help="developers: fill data/ with hard links to the sources")
    k.add_argument("parts", nargs="*", metavar="PART", help=parts_help)
    k.set_defaults(func=cmd_link)
    k = sub.add_parser("pack", help="developers: write the bundle of each part from the sources")
    k.add_argument("parts", nargs="*", metavar="PART", help=parts_help)
    k.add_argument("--out", help="folder for the bundles (default: bundles/)")
    k.add_argument("--force", action="store_true", help="write a bundle again if it is there")
    k.set_defaults(func=cmd_pack)
    m = sub.add_parser("manifest", help="developers: write the manifests from the provenance table")
    m.add_argument("parts", nargs="*", metavar="PART", help=parts_help)
    m.add_argument("--rehash", action="store_true", help="hash every source (default: only new or resized ones)")
    m.set_defaults(func=cmd_manifest)
    return p


def main(argv: list[str] | None = None, root: Path | None = None) -> int:
    args = parser().parse_args(argv)
    repo = Repo(Path(root) if root else Path(__file__).resolve().parents[1])
    try:
        return args.func(repo, args)
    except InputsError as e:
        print(e)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
