"""Reseal changed JSON to exercise arithmetic verification after the hash checks."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from cycle5 import verify as ref
from cycle5.replay import generate

RESULTS = ref.HERE / "results"


class Evidence(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.directory = Path(scratch.name) / "records"
        shutil.copytree(RESULTS, self.directory)
        self.manifest = self.directory / "manifest.json"

    def tamper(self, name, edit):
        path = self.directory / (name + ".json")
        data = ref.read(RESULTS / path.name)
        edit(data)
        path.write_bytes(ref.pack(data))
        manifest = ref.read(RESULTS / "manifest.json")
        manifest["files"][path.name] = ref.digest(path)
        self.manifest.write_bytes(ref.pack(manifest))
        self.addCleanup(shutil.copyfile, RESULTS / path.name, path)
        return ref.envelope(self.manifest)

    def test_seed_corruption(self):
        for key, value in (
            ("bad_k", []),
            ("ordinary", ["18547", "9279"]),
            ("T", "-27826"),
            ("R", ["43185916", "27826"]),
            ("R", ["21592959", "13913"]),
        ):
            with self.subTest(key=key):
                data = self.tamper("seed", lambda x: x["line"].update({key: value}))
                row = next(i for i in data["positive"]["rows"] if tuple(i["v"]) == ref.SEED)
                with self.assertRaises(ValueError):
                    ref.verify_seed(data["seed"], row)

    def test_positive_corruption(self):
        def seed(data):
            return next(i for i in data["rows"] if tuple(i["v"]) == ref.SEED)

        for edit in (
            lambda x: seed(x)["v"].__setitem__(0, -7),
            lambda x: seed(x)["charts"].pop(),
            lambda x: seed(x)["charts"][0]["pass_counts"].__setitem__(1, False),
            lambda x: seed(x)["witness"].update(content="521"),
            lambda x: x["rows"].append(x["rows"][0]),
        ):
            data = self.tamper("positive", edit)
            with self.assertRaises(ValueError):
                ref.audit(data)

    def test_support_corruption(self):
        data = self.tamper("cases", lambda x: x[0]["word"].__setitem__(1, "114362"))
        with self.assertRaises(ValueError):
            ref.verify_cases(data["cases"])
        run = subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                "-O",
                str(ref.HERE / "verify.py"),
                str(self.manifest),
                "--full",
            ],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("direct examples", run.stderr)

    def test_missing_best_and_changed_cap(self):
        ref.verify_cost(ref.read(RESULTS / "cost.json"))
        for change in (lambda x: x["rows"].pop(0), lambda x: x["cap"].__setitem__(0, "499")):
            data = self.tamper("cost", change)
            with self.assertRaises(ValueError):
                ref.verify_cost(data["cost"])

    def test_unsafe_manifest(self):
        for name in ("../escape", "/absolute.json"):
            altered = ref.read(RESULTS / "manifest.json")
            altered["files"][name] = altered["files"].pop("seed.json")
            self.manifest.write_bytes(ref.pack(altered))
            with self.assertRaises(ValueError):
                ref.envelope(self.manifest)
        self.manifest.write_text('{"schema":1,"schema":1}\n')
        with self.assertRaisesRegex(ValueError, "duplicate"):
            ref.envelope(self.manifest)

    def test_extra_missing_and_stale(self):
        with self.assertRaises(ValueError):
            generate(self.directory)
        extra = self.directory / "extra"
        extra.touch()
        with self.assertRaises(ValueError):
            ref.envelope(self.manifest)
        (self.directory / "zero.json").replace(extra)
        with self.assertRaises(ValueError):
            ref.envelope(self.manifest)

    def test_cli(self):
        def call(*args):
            return subprocess.run(
                [sys.executable, "-B", "-m", "cycle5", *args],
                cwd=ref.HERE.parent,
                capture_output=True,
                text=True,
            )

        self.assertEqual(call("--help").returncode, 0)
        self.assertEqual(
            json.loads(call("seed", "213329", "--reciprocal").stdout)["degree"], "331086332"
        )
        self.assertEqual(json.loads(call("seed", "394623").stdout)["status"], "miss")
        for value in ("+5", "005", "2", "0", "False", "-3"):
            self.assertNotEqual(call("seed", value).returncode, 0)

    def test_exclusive_classes(self):
        from math import gcd

        old = ref.read(ref.OLD / "catalogue.json")
        events = {(int(t["a"]), int(r["T"])) for r in old["lines"] for t in r["transfers"]}
        data = ref.envelope(RESULTS / "manifest.json")
        rows = data["cost"]["rows"] + [dict(line=data["seed"]["line"], examples=data["cases"][:4])]
        events.update(
            (int(s["residue"]), int(r["line"]["T"])) for r in rows for s in r["line"]["reciprocal"]
        )
        self.assertEqual(len(events), 78)
        self.assertFalse(any(a == 1 for a, t in events))
        for r in rows:
            for case in r["examples"][2:]:
                p = int(case["base"])
                self.assertTrue(all(gcd(p, t) == 1 for a, t in events))
                self.assertEqual(sum(p % t == a for a, t in events), 1)
