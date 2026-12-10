"""Tests for scripts/inputs.py. Run: python3 -m unittest discover -s tests"""
from __future__ import annotations

import contextlib
import errno
import hashlib
import importlib.util
import io
import os
import shutil
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("inputs", HERE / "scripts" / "inputs.py")
inputs = importlib.util.module_from_spec(_spec)
sys.modules["inputs"] = inputs  # dataclasses look the module up
_spec.loader.exec_module(inputs)

#: path -> (content, part)
FILES = {"data/a/x.txt": (b"alpha\n", "core"), "data/y.bin": (bytes(range(256)) * 50, "core"),
         "data/big/m1.bin": (bytes(range(7)) * 300, "scrna"), "data/big/m2.bin": (b"m2" * 99, "scrna")}
CORE = [p for p, (_, part) in FILES.items() if part == "core"]
SCRNA = [p for p, (_, part) in FILES.items() if part == "scrna"]


class InputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="inputs-test-"))
        self.src = self.tmp / "src"
        self.root = self.tmp / "repo"
        (self.root / "data").mkdir(parents=True)
        lines = ["path\tpart\tsource\tnote"]
        for path, (data, part) in FILES.items():
            s = self.src / Path(path).name
            s.parent.mkdir(parents=True, exist_ok=True)
            s.write_bytes(data)
            lines.append(f"{path}\t{part}\t{s}\ttest")
        (self.root / "data/PROVENANCE.local.tsv").write_text("\n".join(lines) + "\n")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_cli(self, *argv, root=None):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), mock.patch.dict(os.environ, {inputs.URL_VAR: ""}):
            code = inputs.main(list(argv), root=root or self.root)
        return code, out.getvalue()

    def bundle_id(self, part, root=None):
        m = Path(root or self.root) / f"data/INPUTS_MANIFEST.{part}.tsv"
        return hashlib.sha256(m.read_bytes()).hexdigest()[:8]

    def bundle_name(self, part):
        return f"tgrn-paper-code-data-{part}-{self.bundle_id(part)}.tar.gz"

    def clone(self, name="clone"):
        """A second checkout with only the tracked manifests in data/."""
        other = self.tmp / name
        (other / "data").mkdir(parents=True)
        for part in inputs.PARTS:
            shutil.copy(self.root / f"data/INPUTS_MANIFEST.{part}.tsv", other / "data")
        return other

    def packed(self):
        """Write the manifests and the bundle of each part to tmp/b. Return part -> bundle path."""
        self.assertEqual(self.run_cli("manifest")[0], 0)
        code, out = self.run_cli("pack", "--out", str(self.tmp / "b"))
        self.assertEqual(code, 0, out)
        return {part: self.tmp / "b" / self.bundle_name(part) for part in inputs.PARTS}

    def files_in(self, root):
        return sorted(p.relative_to(root).as_posix() for p in (root / "data").rglob("*") if p.is_file())

    def test_manifest_and_id(self):
        code, out = self.run_cli("manifest")
        self.assertEqual(code, 0, out)
        core = (self.root / "data/INPUTS_MANIFEST.core.tsv").read_text().splitlines()
        self.assertEqual(core[0], "path\tsize\tsha256")
        self.assertEqual(core[1], f"data/a/x.txt\t6\t{hashlib.sha256(b'alpha\n').hexdigest()}")
        self.assertEqual([ln.split("\t")[0] for ln in core[1:]], sorted(CORE))
        scrna = (self.root / "data/INPUTS_MANIFEST.scrna.tsv").read_text().splitlines()
        self.assertEqual([ln.split("\t")[0] for ln in scrna[1:]], sorted(SCRNA))
        _, out = self.run_cli("id")
        for part in inputs.PARTS:
            self.assertIn(self.bundle_name(part), out)
        _, out = self.run_cli("id", "scrna")
        self.assertNotIn("core", out)
        self.assertEqual(self.run_cli("id", "other")[0], 1)

    def test_part_ids_are_independent(self):
        self.run_cli("manifest")
        before = self.bundle_id("scrna")
        (self.src / "x.txt").write_bytes(b"alpha, longer\n")
        self.run_cli("manifest")
        self.assertEqual(self.bundle_id("scrna"), before)

    def test_manifest_needs_known_parts(self):
        prov = self.root / "data/PROVENANCE.local.tsv"
        text = prov.read_text()
        prov.write_text(text.replace("\tscrna\t", "\tother\t", 1))
        code, out = self.run_cli("manifest")
        self.assertEqual(code, 1)
        self.assertIn("unknown part 'other'", out)
        prov.write_text("path\tsource\tnote\n" + "".join(f"{p}\t/x\tn\n" for p in FILES))
        code, out = self.run_cli("manifest")
        self.assertEqual(code, 1)
        self.assertIn("no part column", out)

    def test_path_in_two_parts_is_refused(self):
        self.run_cli("manifest")
        core = self.root / "data/INPUTS_MANIFEST.core.tsv"
        scrna = self.root / "data/INPUTS_MANIFEST.scrna.tsv"
        scrna.write_text(scrna.read_text() + core.read_text().splitlines()[1] + "\n")
        code, out = self.run_cli("check")
        self.assertEqual(code, 1)
        self.assertIn("in the manifests of two parts", out)

    def test_link_makes_hard_links(self):
        self.run_cli("manifest")
        code, out = self.run_cli("link")
        self.assertEqual(code, 0, out)
        for path in FILES:
            dest = self.root / path
            self.assertTrue(os.path.samefile(dest, self.src / dest.name))
            self.assertEqual(dest.stat().st_nlink, 2)
        self.assertEqual(self.run_cli("check")[0], 0)
        code, out = self.run_cli("link")
        self.assertIn(f"already linked {len(FILES)}", out)

    def test_link_one_part(self):
        self.run_cli("manifest")
        code, out = self.run_cli("link", "core")
        self.assertEqual(code, 0, out)
        self.assertEqual(self.files_in(self.root), sorted(["data/INPUTS_MANIFEST.core.tsv",
                                                           "data/INPUTS_MANIFEST.scrna.tsv",
                                                           "data/PROVENANCE.local.tsv", *CORE]))

    def test_link_refuses_changed_source(self):
        self.run_cli("manifest")
        (self.src / "x.txt").write_bytes(b"ALPHA\n")  # same size, other content
        code, out = self.run_cli("link")
        self.assertEqual(code, 1)
        self.assertIn("source changed: data/a/x.txt", out)
        self.assertFalse((self.root / "data/y.bin").exists())

    def test_link_falls_back_to_copy_across_devices(self):
        self.run_cli("manifest")
        with mock.patch.object(inputs.os, "link", side_effect=OSError(errno.EXDEV, "cross-device")):
            code, out = self.run_cli("link")
        self.assertEqual(code, 0, out)
        self.assertIn("copied, not linked (cross-device): data/y.bin", out)
        self.assertFalse(os.path.samefile(self.root / "data/y.bin", self.src / "y.bin"))
        self.assertEqual(self.run_cli("check")[0], 0)

    def test_link_does_not_hide_other_errors(self):
        self.run_cli("manifest")
        with mock.patch.object(inputs.os, "link", side_effect=PermissionError(errno.EPERM, "no")):
            with self.assertRaises(PermissionError):
                self.run_cli("link")

    def test_check_finds_problems(self):
        self.run_cli("manifest")
        code, out = self.run_cli("check")  # data/ is empty
        self.assertEqual(code, 1)
        self.assertIn("core: missing, not deployed", out)
        self.run_cli("link")
        dest = self.root / "data/a/x.txt"
        dest.unlink()  # break the link first, so the source stays intact
        dest.write_bytes(b"ALPHA\n")
        code, out = self.run_cli("check")
        self.assertEqual(code, 1)
        self.assertIn("changed data/a/x.txt", out)
        self.assertIn("core: 1 problem(s)", out)
        self.assertEqual(self.run_cli("check", "--quick")[0], 0)
        self.assertEqual(self.run_cli("check", "scrna")[0], 0)
        self.assertEqual((self.src / "x.txt").read_bytes(), b"alpha\n")

    def test_check_reports_optional_part_as_missing(self):
        self.run_cli("manifest")
        self.run_cli("link", "core")
        code, out = self.run_cli("check")
        self.assertEqual(code, 0, out)
        self.assertIn(f"core: all {len(CORE)} file(s) match", out)
        self.assertIn("scrna: missing, not deployed", out)
        self.assertIn("optional", out)
        self.assertNotIn("problem", out)
        self.assertEqual(self.run_cli("check", "scrna")[0], 0)
        (self.root / SCRNA[0]).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(self.src / Path(SCRNA[0]).name, self.root / SCRNA[0])  # one of two files: not complete
        code, out = self.run_cli("check")
        self.assertEqual(code, 1)
        self.assertIn(f"missing {SCRNA[1]}", out)
        self.assertIn("scrna: 1 problem(s)", out)

    def test_pack_then_deploy_into_clone(self):
        bundles = self.packed()
        for part, bundle in bundles.items():
            with tarfile.open(bundle) as t:
                names = t.getnames()
            self.assertEqual(names[:2], [f"data/INPUTS_MANIFEST.{part}.tsv", f"data/BUNDLE.{part}.json"])
            self.assertEqual(sorted(names[2:]), sorted(p for p, (_, q) in FILES.items() if q == part))
        other = self.clone()
        code, out = self.run_cli("deploy", str(bundles["scrna"]), str(bundles["core"]), root=other)
        self.assertEqual(code, 0, out)
        self.assertEqual(self.run_cli("check", root=other)[0], 0)
        for path, (data, _) in FILES.items():
            self.assertEqual((other / path).read_bytes(), data)
        self.assertTrue((other / "data/BUNDLE.core.json").is_file())
        self.assertTrue((other / "data/BUNDLE.scrna.json").is_file())
        self.assertEqual(list(other.rglob("*.part")), [])

    def test_deploy_without_argument_takes_every_bundle_in_bundles(self):
        bundles = self.packed()
        other = self.clone()
        (other / "bundles").mkdir()
        shutil.copy(bundles["core"], other / "bundles")
        code, out = self.run_cli("deploy", root=other)
        self.assertEqual(code, 0, out)
        self.assertIn("core: bundle", out)
        self.assertIn("The scrna part is optional", out)
        self.assertFalse((other / SCRNA[0]).exists())
        shutil.copy(bundles["scrna"], other / "bundles")
        code, out = self.run_cli("deploy", root=other)
        self.assertEqual(code, 0, out)
        self.assertIn("scrna: bundle", out)
        code, out = self.run_cli("check", root=other)
        self.assertEqual(code, 0, out)
        self.assertNotIn("missing", out)

    def test_deploy_downloads_from_base_url(self):
        bundles = self.packed()
        other = self.clone()
        url = bundles["core"].parent.as_uri()
        code, out = self.run_cli("deploy", "--url", url, root=other)  # no part: only the core part
        self.assertEqual(code, 0, out)
        self.assertIn("downloading", out)
        self.assertFalse((other / SCRNA[0]).exists())
        self.assertEqual(self.run_cli("check", root=other)[0], 0)
        code, out = self.run_cli("deploy", "scrna", "--url", url, root=other)
        self.assertEqual(code, 0, out)
        self.assertIn(self.bundle_name("scrna"), out)
        self.assertTrue((other / SCRNA[0]).exists())

    def test_deploy_without_source_changes_nothing(self):
        self.run_cli("manifest")
        other = self.clone()
        code, out = self.run_cli("deploy", root=other)
        self.assertEqual(code, 1)
        self.assertIn("no base URL", out)
        code, out = self.run_cli("deploy", "scrna", root=other)
        self.assertEqual(code, 1)
        self.assertIn("no base URL", out)

    def test_deploy_refuses_other_manifest(self):
        bundles = self.packed()
        other = self.clone()
        (other / "data/INPUTS_MANIFEST.core.tsv").write_text("path\tsize\tsha256\n")
        code, out = self.run_cli("deploy", str(bundles["core"]), root=other)
        self.assertEqual(code, 1)
        self.assertIn(f"the core bundle is {self.bundle_id('core')}", out)

    def test_deploy_refuses_bundle_of_other_part(self):
        bundles = self.packed()
        other = self.clone()
        (other / "bundles").mkdir()
        shutil.copy(bundles["scrna"], other / "bundles" / self.bundle_name("core"))
        code, out = self.run_cli("deploy", "core", root=other)
        self.assertEqual(code, 1)
        self.assertIn("this is the scrna bundle, not the core bundle", out)
        code, out = self.run_cli("deploy", str(bundles["scrna"]), str(bundles["scrna"]), root=other)
        self.assertEqual(code, 1)
        self.assertIn("a second scrna bundle", out)
        self.assertEqual(self.files_in(other), ["data/INPUTS_MANIFEST.core.tsv", "data/INPUTS_MANIFEST.scrna.tsv"])

    def test_deploy_refuses_bad_member_and_leaves_nothing(self):
        bundles = self.packed()
        bad = self.tmp / "bad.tar.gz"
        with tarfile.open(bad, "w:gz") as t:
            t.add(self.root / "data/INPUTS_MANIFEST.scrna.tsv", arcname="data/INPUTS_MANIFEST.scrna.tsv")
            t.add(self.src / Path(SCRNA[0]).name, arcname=SCRNA[0])
            ti = tarfile.TarInfo(SCRNA[1])
            data = FILES[SCRNA[1]][0]
            ti.size = len(data)
            t.addfile(ti, io.BytesIO(data.upper()))
        other = self.clone()
        # A good core bundle first: the bad scrna bundle must stop both
        code, out = self.run_cli("deploy", str(bundles["core"]), str(bad), root=other)
        self.assertEqual(code, 1)
        self.assertIn(f"does not match the manifest: {SCRNA[1]}", out)
        self.assertIn("nothing changed", out)
        self.assertEqual(self.files_in(other), ["data/INPUTS_MANIFEST.core.tsv", "data/INPUTS_MANIFEST.scrna.tsv"])

    def test_deploy_refuses_unlisted_member(self):
        self.run_cli("manifest")
        bad = self.tmp / "evil.tar.gz"
        with tarfile.open(bad, "w:gz") as t:
            t.add(self.root / "data/INPUTS_MANIFEST.core.tsv", arcname="data/INPUTS_MANIFEST.core.tsv")
            t.add(self.src / "x.txt", arcname="data/../../escape.txt")
        other = self.clone()
        code, out = self.run_cli("deploy", str(bad), root=other)
        self.assertEqual(code, 1)
        self.assertIn("unexpected member", out)
        self.assertFalse((self.tmp / "escape.txt").exists())

    def test_deploy_refuses_member_of_other_part(self):
        self.run_cli("manifest")
        bad = self.tmp / "mixed.tar.gz"
        with tarfile.open(bad, "w:gz") as t:
            t.add(self.root / "data/INPUTS_MANIFEST.core.tsv", arcname="data/INPUTS_MANIFEST.core.tsv")
            t.add(self.src / Path(SCRNA[0]).name, arcname=SCRNA[0])
        other = self.clone()
        code, out = self.run_cli("deploy", str(bad), root=other)
        self.assertEqual(code, 1)
        self.assertIn(f"unexpected member in the core bundle: {SCRNA[0]}", out)

    def test_pack_one_part(self):
        self.run_cli("manifest")
        code, out = self.run_cli("pack", "core", "--out", str(self.tmp / "b"))
        self.assertEqual(code, 0, out)
        self.assertEqual([p.name for p in (self.tmp / "b").iterdir()], [self.bundle_name("core")])

    def test_pack_refuses_changed_source(self):
        self.run_cli("manifest")
        (self.src / "y.bin").write_bytes(bytes(reversed(FILES["data/y.bin"][0])))
        code, out = self.run_cli("pack", "--out", str(self.tmp / "b"))
        self.assertEqual(code, 1)
        self.assertIn("source changed: data/y.bin", out)
        self.assertEqual(list((self.tmp / "b").iterdir()), [])

    def test_bad_paths_are_rejected(self):
        for path in ("/abs/x", "data/../x", "other/x", "data/INPUTS_MANIFEST.core.tsv",
                     "data/INPUTS_MANIFEST.scrna.tsv", "data/BUNDLE.core.json"):
            with self.assertRaises(inputs.InputsError):
                inputs.check_input_path(path)


if __name__ == "__main__":
    unittest.main()
