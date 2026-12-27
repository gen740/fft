"""Regression checks for the standalone FFT. Run from the repository root."""

import cmath
import csv
import io
import math
from pathlib import Path
import random
import unittest

from . import plan, validate
from .matrix import check
from .count import short_count

CASES = [
    (real, policy)
    for real in (False, True)
    for policy in (("short", "direct", "guard") if real else ("short", "direct", "guard", "mixed", "flops"))
]


class TransformTests(unittest.TestCase):
    def test_matrix_and_reuse(self):
        rng = random.Random(1273)
        for n in (2, 4, 8, 16, 32, 64):
            roots = [cmath.exp(2j * math.pi * k / n) for k in range(n)]
            for real, policy in CASES:
                with self.subTest(n=n, real=real, policy=policy):
                    f = plan(n, real=real, policy=policy)
                    checked = check(io.StringIO(f.slp))
                    self.assertEqual(checked[:2], (n, f.ops))
                    self.assertEqual(checked[3], n * (n + 2) if real else 4 * n * n)
                    x = [
                        rng.random() if real else complex(rng.random(), rng.random())
                        for _ in range(n)
                    ]
                    y = f(x)
                    self.assertEqual(len(y), n // 2 + 1 if real else n)
                    for k, z in enumerate(y):
                        gold = sum(v * roots[(j * k) % n] for j, v in enumerate(x))
                        self.assertAlmostEqual(z, gold, places=11)
                    self.assertEqual(f([0] * n), [0j] * len(y))
                    self.assertEqual(f(x), y)

    def test_cpp_export(self):
        for real, policy in CASES:
            f = plan(64, real=real, policy=policy)
            output = io.StringIO()
            f.write_cpp(output)
            text = output.getvalue()
            self.assertIn(f.sha256, text)
            self.assertEqual(text.count("std::fma("), f.fma)
            self.assertEqual(text.count("    y["), 33 if real else 64)

    def test_reject_bad_inputs(self):
        for n in (0, -1, 1, 3, 24, 4.0):
            with self.assertRaises(ValueError):
                plan(n)
        with self.assertRaises(ValueError):
            plan(4, policy="unknown")
        with self.assertRaises(ValueError):
            plan(4, real=True, policy="mixed")
        with self.assertRaises(ValueError):
            plan(4)([1, 2])
        with self.assertRaises(TypeError):
            plan(2, real=True)([1j, 2])

    def test_tampering(self):
        for real in (False, True):
            f = plan(32, real=real)
            for stream, checker in ((f.proof, validate), (f.slp, check)):
                prefix, rest = stream.split("ABFMA 3 ")
                lines = rest.splitlines(keepends=True)
                for fault in ("sign", "scale", "order"):
                    bad = lines[:]
                    if fault == "order":
                        bad[-1], bad[-2] = bad[-2], bad[-1]
                    else:
                        j = next(
                            i
                            for i, s in enumerate(lines)
                            if s.startswith("F ") and int(s.split()[-1])
                        )
                        _, a, b, c = lines[j].split()
                        bad[j] = f"F {a} {-int(b)} {c}\n" if fault == "sign" else f"F {a} {b} 0\n"
                    with self.subTest(real=real, check=checker.__name__, fault=fault):
                        with self.assertRaises(AssertionError):
                            checker(io.StringIO(prefix + "ABFMA 3 " + "".join(bad)))


class ReferenceTests(unittest.TestCase):
    def test_direct(self):
        for m in range(3, 11):
            for real in (True, False):
                p = plan(1 << m, real=real, policy="direct")
                self.assertEqual(p.ops, short_count(1 << m, real=real))

    def test_short_count(self):
        for m in range(3, 101):
            n = 1 << m
            t = short_count(n)
            self.assertEqual(72*t, (168*m - 145)*n + 504 - 8*(-1)**m)
            if m >= 4:
                self.assertEqual(t, 2*short_count(n, real=True) + n + 2)
        with self.assertRaises(ValueError):
            short_count(12)

    def test_frozen_programs(self):
        # Archived counts and hashes were generated independently of this port.
        with Path(__file__).with_name("reference.csv").open() as src:
            for row in csv.DictReader(src):
                n = int(row["n"])
                real = row["kind"] == "real"
                with self.subTest(n=n, real=real, policy=row["policy"]):
                    f = plan(n, real=real, policy=row["policy"])
                    self.assertEqual(
                        (f.add, f.fma, f.ops, f.depth),
                        tuple(int(row[k]) for k in ("add", "fma", "ops", "depth")),
                    )
                    self.assertEqual(f.sha256, row["sha256"])
                    del f


if __name__ == "__main__":
    unittest.main()
