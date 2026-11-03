#!/usr/bin/env python3
"""Manage the input files in data/ (see README.md and docs/INPUTS.md).

    python3 scripts/inputs.py id                 # print the bundle id and the bundle name
    python3 scripts/inputs.py check [--quick]    # verify data/ against data/INPUTS_MANIFEST.tsv
    python3 scripts/inputs.py deploy [BUNDLE] [--url BASE]
                                                 # fill data/ from a bundle file, bundles/, or a download
    python3 scripts/inputs.py link               # developers: fill data/ with hard links to the sources
    python3 scripts/inputs.py pack [--out DIR] [--force]
                                                 # developers: write the bundle from the sources
    python3 scripts/inputs.py manifest [--rehash]
                                                 # developers: write the manifest from the provenance table

The manifest (path, size, sha256) is tracked by git. The bundle id is the first 8 hex digits of the
manifest's sha256, and the bundle is tgrn-paper-code-data-<id>.tar.gz. Its first member is
data/INPUTS_MANIFEST.tsv, then data/BUNDLE.json, then every input at its repo path. The developer
commands read data/PROVENANCE.local.tsv (path, source, note), which maps each repo path to its
source on this machine and is not tracked.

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

BUNDLE_PREFIX = "tgrn-paper-code-data-"
MANIFEST_PATH = "data/INPUTS_MANIFEST.tsv"
BUNDLE_INFO_PATH = "data/BUNDLE.json"
PROVENANCE_PATH = "data/PROVENANCE.local.tsv"
URL_VAR = "TGRN_PAPER_DATA_URL"
MANIFEST_COLUMNS = ["path", "size", "sha256"]
# Files in data/ that belong to the tooling, not to the inputs.
TOOL_FILES = {MANIFEST_PATH, BUNDLE_INFO_PATH, PROVENANCE_PATH, "data/PROVENANCE.example.tsv"}
CHUNK = 1 << 20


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

    @property
    def manifest(self) -> Path:
        return self.at(MANIFEST_PATH)

    def bundle_id(self) -> str:
        return sha256_file(self.manifest)[:8]

    def bundle_name(self) -> str:
        return f"{BUNDLE_PREFIX}{self.bundle_id()}.tar.gz"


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


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_manifest(repo: Repo) -> list[Row]:
    if not repo.manifest.is_file():
        raise InputsError(f"no {MANIFEST_PATH}")
    rows = [Row(check_input_path(r["path"]), int(r["size"]), r["sha256"]) for r in read_tsv(repo.manifest)]
    if len({r.path for r in rows}) != len(rows):
        raise InputsError(f"{MANIFEST_PATH} lists a path twice")
    return rows


def read_provenance(repo: Repo) -> dict[str, Path]:
    p = repo.at(PROVENANCE_PATH)
    if not p.is_file():
        raise InputsError(f"no {PROVENANCE_PATH}: copy data/PROVENANCE.example.tsv and set the sources")
    out: dict[str, Path] = {}
    for r in read_tsv(p):
        path = check_input_path(r["path"])
        if path in out:
            raise InputsError(f"{PROVENANCE_PATH} lists {path} twice")
        out[path] = Path(r["source"]).expanduser()
    return out


def sources_for(repo: Repo, rows: list[Row]) -> list[tuple[Row, Path]]:
    """Source of each manifest row, with a cheap existence and size check (no hashing)."""
    prov = read_provenance(repo)
    out, bad = [], []
    for r in rows:
        src = prov.get(r.path)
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
    print(f"bundle id {repo.bundle_id()}")
    print(f"bundle name {repo.bundle_name()}")
    return 0


def problems(repo: Repo, quick: bool) -> list[str]:
    bad = []
    for r in read_manifest(repo):
        p = repo.at(r.path)
        if not p.is_file():
            bad.append(f"missing {r.path}")
        elif p.stat().st_size != r.size:
            bad.append(f"wrong size {r.path}")
        elif not quick and sha256_file(p) != r.sha256:
            bad.append(f"changed {r.path}")
    return bad


def cmd_check(repo: Repo, args) -> int:
    rows = read_manifest(repo)
    bad = problems(repo, args.quick)
    known = {r.path for r in rows} | TOOL_FILES
    extra = sorted(rel for p in repo.at("data").rglob("*")
                   if p.is_file() and (rel := p.relative_to(repo.root).as_posix()) not in known)
    for line in bad:
        print(line)
    for rel in extra:
        print(f"note: not in the manifest {rel}")
    what = "size" if args.quick else "size and sha256"
    if bad:
        print(f"{len(bad)} problem(s) in {len(rows)} file(s) (bundle {repo.bundle_id()})")
        return 1
    print(f"all {len(rows)} file(s) match {MANIFEST_PATH} by {what} (bundle {repo.bundle_id()})")
    return 0


def cmd_manifest(repo: Repo, args) -> int:
    prov = read_provenance(repo)
    old = {r.path: r for r in read_manifest(repo)} if repo.manifest.is_file() else {}
    rows, hashed, kept, missing = [], 0, 0, []
    for path, src in sorted(prov.items()):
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
    if missing:
        raise InputsError("\n".join(missing) + f"\n{len(missing)} problem(s); manifest not written")
    tmp = repo.manifest.with_name(repo.manifest.name + ".part")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(MANIFEST_COLUMNS)
        for r in rows:
            w.writerow([r.path, r.size, r.sha256])
    os.replace(tmp, repo.manifest)
    print(f"wrote {len(rows)} file(s) to {MANIFEST_PATH}: {hashed} hashed, {kept} kept (bundle {repo.bundle_id()})")
    return 0


def cmd_link(repo: Repo, args) -> int:
    pairs = sources_for(repo, read_manifest(repo))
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
    print(f"linked {linked}, copied {len(copied)}, already linked {already} (bundle {repo.bundle_id()})")
    if already:
        print("files already linked were not hashed again: run check to verify them")
    return 0


def _add_bytes(tar: tarfile.TarFile, name: str, data: bytes) -> None:
    ti = tarfile.TarInfo(name)
    ti.size, ti.mtime, ti.mode = len(data), int(time.time()), 0o644
    tar.addfile(ti, io.BytesIO(data))


def cmd_pack(repo: Repo, args) -> int:
    rows = read_manifest(repo)
    name = repo.bundle_name()
    out_dir = Path(args.out).resolve() if args.out else repo.at("bundles")
    out = out_dir / name
    if out.exists() and not args.force:
        print(f"{out} is already there (same id, same files). Use --force to write it again.")
        return 0
    pairs = sources_for(repo, rows)
    info = json.dumps({
        "id": repo.bundle_id(), "name": name, "made": time.strftime("%Y-%m-%d %H:%M:%S"),
        "commit": git_commit(repo), "files": len(rows), "bytes": sum(r.size for r in rows),
    }, indent=2).encode() + b"\n"
    out_dir.mkdir(parents=True, exist_ok=True)
    part = out.with_name(name + ".part")
    try:
        with tarfile.open(part, "w:gz", compresslevel=6, format=tarfile.PAX_FORMAT) as tar:
            _add_bytes(tar, MANIFEST_PATH, repo.manifest.read_bytes())
            _add_bytes(tar, BUNDLE_INFO_PATH, info)
            for r, src in pairs:
                ti = tarfile.TarInfo(r.path)
                ti.size, ti.mtime, ti.mode = r.size, int(src.stat().st_mtime), 0o644
                with open(src, "rb") as f:
                    rd = HashingReader(f)
                    tar.addfile(ti, rd)  # streams the source into the archive and hashes it on the way
                if rd.h.hexdigest() != r.sha256:
                    raise InputsError(f"source changed: {r.path} ({src}); no bundle written")
    except BaseException:
        part.unlink(missing_ok=True)
        raise
    part.replace(out)
    print(f"bundle {repo.bundle_id()}: {out} ({len(rows)} file(s), {out.stat().st_size} bytes)")
    return 0


def _copy_hashing(src, dest: Path) -> tuple[str, int]:
    h, n = hashlib.sha256(), 0
    with open(dest, "wb") as f:
        while b := src.read(CHUNK):
            h.update(b)
            n += len(b)
            f.write(b)
    return h.hexdigest(), n


def unpack_verified(repo: Repo, stream) -> int:
    """Stream a bundle into data/. Each file goes to <path>.part and is checked against the manifest.
    The .part files are renamed into place only when every file is present and correct."""
    rows = {r.path: r for r in read_manifest(repo)}
    want = repo.manifest.read_bytes()
    parts: dict[str, Path] = {}
    info = None
    try:
        with tarfile.open(fileobj=stream, mode="r|gz") as tar:
            first = tar.next()
            if first is None or first.name != MANIFEST_PATH or not first.isfile():
                raise InputsError(f"not an input bundle (first member is not {MANIFEST_PATH})")
            got = tar.extractfile(first).read()
            if got != want:
                raise InputsError(f"the bundle is {hashlib.sha256(got).hexdigest()[:8]}, "
                                  f"this commit needs {repo.bundle_id()}")
            while (m := tar.next()) is not None:  # not `for m in tar`: that restarts at the first member
                if m.name == BUNDLE_INFO_PATH and m.isfile() and info is None:
                    info = tar.extractfile(m).read()
                    continue
                r = rows.get(m.name)
                if r is None or not m.isfile() or m.name in parts:
                    raise InputsError(f"unexpected member in bundle: {m.name}")
                dest = repo.at(r.path)
                dest.parent.mkdir(parents=True, exist_ok=True)
                part = parts[r.path] = dest.with_name(dest.name + ".part")
                digest, n = _copy_hashing(tar.extractfile(m), part)
                if n != r.size or digest != r.sha256:
                    raise InputsError(f"file in bundle does not match the manifest: {r.path}")
                os.utime(part, (m.mtime, m.mtime))
        missing = sorted(rows.keys() - parts.keys())
        if missing:
            raise InputsError("missing in bundle:\n  " + "\n  ".join(missing))
    except BaseException:
        for p in parts.values():
            p.unlink(missing_ok=True)
        raise
    for path, part in parts.items():
        replace_into_place(part, repo.at(path))
    if info is not None:
        repo.at(BUNDLE_INFO_PATH).write_bytes(info)
    return len(parts)


def cmd_deploy(repo: Repo, args) -> int:
    name = repo.bundle_name()
    try:
        if args.bundle:
            where = str(Path(args.bundle).resolve())
            stream = open(where, "rb")
        elif (local := repo.at("bundles") / name).is_file():
            where = f"bundles/{name}"
            stream = open(local, "rb")
        else:
            base = args.url or env_value(repo, URL_VAR)
            if not base:
                raise InputsError(f"no bundle given, no bundles/{name}, and no base URL "
                                  f"(set {URL_VAR} or pass --url); nothing changed")
            where = f"{base.rstrip('/')}/{name}"
            print(f"downloading {where}")
            stream = urllib.request.urlopen(where)
        with stream:
            n = unpack_verified(repo, stream)
    except (OSError, tarfile.TarError, EOFError, zlib.error) as e:
        raise InputsError(f"deploy failed: {e}; nothing changed") from e
    bad = problems(repo, quick=True)  # every file was hashed while it was unpacked
    if bad:
        raise InputsError("\n".join(bad) + f"\n{len(bad)} problem(s) after deploying")
    print(f"bundle {repo.bundle_id()}: {n} file(s) verified (size and sha256) and placed in data/ from {where}")
    return 0


# ---------------------------------------------------------------- CLI

def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="inputs.py", description="Manage the input files in data/.")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")
    sub.add_parser("id", help="print the bundle id and the bundle name").set_defaults(func=cmd_id)
    c = sub.add_parser("check", help="verify data/ against the manifest")
    c.add_argument("--quick", action="store_true", help="check sizes only (no hashing)")
    c.set_defaults(func=cmd_check)
    d = sub.add_parser("deploy", help="fill data/ from a bundle (file, bundles/, or download)")
    d.add_argument("bundle", nargs="?", help="a bundle file (default: bundles/<name>, else a download)")
    d.add_argument("--url", help=f"base URL of the bundles (default: {URL_VAR} from the environment or .env)")
    d.set_defaults(func=cmd_deploy)
    sub.add_parser("link", help="developers: fill data/ with hard links to the sources").set_defaults(func=cmd_link)
    k = sub.add_parser("pack", help="developers: write the bundle from the sources")
    k.add_argument("--out", help="folder for the bundle (default: bundles/)")
    k.add_argument("--force", action="store_true", help="write the bundle again if it is there")
    k.set_defaults(func=cmd_pack)
    m = sub.add_parser("manifest", help="developers: write the manifest from the provenance table")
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
