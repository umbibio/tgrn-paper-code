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

FILES = {"data/a/x.txt": b"alpha\n", "data/y.bin": bytes(range(256)) * 50}


class InputsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="inputs-test-"))
        self.src = self.tmp / "src"
        self.root = self.tmp / "repo"
        (self.root / "data").mkdir(parents=True)
        lines = ["path\tsource\tnote"]
        for path, data in FILES.items():
            s = self.src / Path(path).name
            s.parent.mkdir(parents=True, exist_ok=True)
            s.write_bytes(data)
            lines.append(f"{path}\t{s}\ttest")
        (self.root / "data/PROVENANCE.local.tsv").write_text("\n".join(lines) + "\n")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_cli(self, *argv, root=None):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = inputs.main(list(argv), root=root or self.root)
        return code, out.getvalue()

    def bundle_id(self, root=None):
        return hashlib.sha256((Path(root or self.root) / "data/INPUTS_MANIFEST.tsv").read_bytes()).hexdigest()[:8]

    def clone(self):
        """A second checkout with only the tracked manifest in data/."""
        other = self.tmp / "clone"
        (other / "data").mkdir(parents=True)
        shutil.copy(self.root / "data/INPUTS_MANIFEST.tsv", other / "data")
        return other

    def packed(self):
        self.assertEqual(self.run_cli("manifest")[0], 0)
        code, out = self.run_cli("pack", "--out", str(self.tmp / "b"))
        self.assertEqual(code, 0, out)
        return self.tmp / "b" / f"tgrn-paper-code-data-{self.bundle_id()}.tar.gz"

    def test_manifest_and_id(self):
        code, _ = self.run_cli("manifest")
        self.assertEqual(code, 0)
        text = (self.root / "data/INPUTS_MANIFEST.tsv").read_text().splitlines()
        self.assertEqual(text[0], "path\tsize\tsha256")
        self.assertEqual(text[1], f"data/a/x.txt\t6\t{hashlib.sha256(b'alpha\n').hexdigest()}")
        _, out = self.run_cli("id")
        self.assertIn(f"tgrn-paper-code-data-{self.bundle_id()}.tar.gz", out)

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
        self.assertIn("already linked 2", out)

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
        self.assertEqual(self.run_cli("check")[0], 1)  # data/ is empty
        self.run_cli("link")
        dest = self.root / "data/a/x.txt"
        dest.unlink()  # break the link first, so the source stays intact
        dest.write_bytes(b"ALPHA\n")
        code, out = self.run_cli("check")
        self.assertEqual(code, 1)
        self.assertIn("changed data/a/x.txt", out)
        self.assertEqual(self.run_cli("check", "--quick")[0], 0)
        self.assertEqual((self.src / "x.txt").read_bytes(), b"alpha\n")

    def test_pack_then_deploy_into_clone(self):
        bundle = self.packed()
        with tarfile.open(bundle) as t:
            names = t.getnames()
        self.assertEqual(names[:2], ["data/INPUTS_MANIFEST.tsv", "data/BUNDLE.json"])
        other = self.clone()
        code, out = self.run_cli("deploy", str(bundle), root=other)
        self.assertEqual(code, 0, out)
        self.assertEqual(self.run_cli("check", root=other)[0], 0)
        for path, data in FILES.items():
            self.assertEqual((other / path).read_bytes(), data)
        self.assertEqual(list(other.rglob("*.part")), [])

    def test_deploy_downloads_from_base_url(self):
        bundle = self.packed()
        other = self.clone()
        code, out = self.run_cli("deploy", "--url", bundle.parent.as_uri(), root=other)
        self.assertEqual(code, 0, out)
        self.assertIn("downloading", out)
        self.assertEqual(self.run_cli("check", root=other)[0], 0)

    def test_deploy_without_source_changes_nothing(self):
        self.run_cli("manifest")
        other = self.clone()
        with mock.patch.dict(os.environ, {inputs.URL_VAR: ""}):
            code, out = self.run_cli("deploy", root=other)
        self.assertEqual(code, 1)
        self.assertIn("no base URL", out)

    def test_deploy_refuses_other_manifest(self):
        bundle = self.packed()
        other = self.clone()
        (other / "data/INPUTS_MANIFEST.tsv").write_text("path\tsize\tsha256\n")
        code, out = self.run_cli("deploy", str(bundle), root=other)
        self.assertEqual(code, 1)
        self.assertIn(f"the bundle is {self.bundle_id()}", out)

    def test_deploy_refuses_bad_member_and_leaves_nothing(self):
        self.run_cli("manifest")
        bad = self.tmp / "bad.tar.gz"
        with tarfile.open(bad, "w:gz") as t:
            t.add(self.root / "data/INPUTS_MANIFEST.tsv", arcname="data/INPUTS_MANIFEST.tsv")
            t.add(self.src / "y.bin", arcname="data/y.bin")
            ti = tarfile.TarInfo("data/a/x.txt")
            ti.size = 6
            t.addfile(ti, io.BytesIO(b"ALPHA\n"))
        other = self.clone()
        code, out = self.run_cli("deploy", str(bad), root=other)
        self.assertEqual(code, 1)
        self.assertIn("does not match the manifest: data/a/x.txt", out)
        self.assertEqual(sorted(p.name for p in other.rglob("*") if p.is_file()), ["INPUTS_MANIFEST.tsv"])

    def test_deploy_refuses_unlisted_member(self):
        self.run_cli("manifest")
        bad = self.tmp / "evil.tar.gz"
        with tarfile.open(bad, "w:gz") as t:
            t.add(self.root / "data/INPUTS_MANIFEST.tsv", arcname="data/INPUTS_MANIFEST.tsv")
            t.add(self.src / "x.txt", arcname="data/../../escape.txt")
        other = self.clone()
        code, out = self.run_cli("deploy", str(bad), root=other)
        self.assertEqual(code, 1)
        self.assertIn("unexpected member", out)
        self.assertFalse((self.tmp / "escape.txt").exists())

    def test_pack_refuses_changed_source(self):
        self.run_cli("manifest")
        (self.src / "y.bin").write_bytes(bytes(reversed(FILES["data/y.bin"])))
        code, out = self.run_cli("pack", "--out", str(self.tmp / "b"))
        self.assertEqual(code, 1)
        self.assertIn("source changed: data/y.bin", out)
        self.assertEqual(list((self.tmp / "b").iterdir()), [])

    def test_bad_paths_are_rejected(self):
        for path in ("/abs/x", "data/../x", "other/x", "data/INPUTS_MANIFEST.tsv"):
            with self.assertRaises(inputs.InputsError):
                inputs.check_input_path(path)


if __name__ == "__main__":
    unittest.main()
