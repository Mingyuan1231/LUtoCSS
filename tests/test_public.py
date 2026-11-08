import json
from pathlib import Path
import random
import subprocess
import sys
import unittest

import numpy as np

from lu_css import Gate, LocalUnitary, Pauli, StabilizerCode, lu_equivalence, to_css
from lu_css._graph import graph_conversion
from lu_css.pauli import canonical_purification, marginal
from .helpers import (assert_witness, density, graph_code, random_code,
                      random_local)


class PublicTests(unittest.TestCase):
    def test_input_validation(self):
        for words in (["X", "Z"], ["X", "-X"], ["-I"], ["XX", "I"], ["A"]):
            with self.subTest(words=words), self.assertRaises(ValueError):
                StabilizerCode.from_paulis(words)
        with self.assertRaises(ValueError):
            StabilizerCode(1, (Pauli(1, 0, 1),))
        for a in ([[1]], [[0, 1], [0, 0]], [[0, 2], [2, 0]], [[0, 0]]):
            with self.assertRaises(ValueError):
                StabilizerCode.from_graph(a)
        for labels, signs in (([4], [0]), ([1], [2]), ([1], []), ([-1], [0])):
            with self.assertRaises(ValueError):
                StabilizerCode.from_tableau(labels, n=1, signs=signs)
        with self.assertRaises(ValueError):
            Gate("Z", 0.25)
        with self.assertRaises(ValueError):
            StabilizerCode.from_paulis([])
        code = StabilizerCode.from_paulis(["XX", "ZZ", "-YY", "II", "XX"])
        self.assertEqual(code.rank, 2)
        self.assertIsNotNone(code.pure_checks())
        self.assertEqual(StabilizerCode.from_tableau([3], n=1, signs=[1]).to_paulis(), ["-Y"])

    def test_empty_and_full_codes(self):
        for n in range(7):
            code = StabilizerCode(n, ())
            self.assertEqual(to_css(code).target, code)
            self.assertEqual(lu_equivalence(code, code).unitary, LocalUnitary.identity(n))
        self.assertIsNone(lu_equivalence(StabilizerCode(0, ()), StabilizerCode(1, ())))

    def test_dense_signed_codes_all_k(self):
        rng = random.Random(20261102)
        for n in range(1, 6):
            for rank in range(n + 1):
                for repetition in range(3):
                    with self.subTest(n=n, rank=rank, repetition=repetition):
                        source = random_code(rng, n, rank)
                        target = random_local(rng, n).conjugate_clifford(source)
                        answer = lu_equivalence(source, target)
                        self.assertIsNotNone(answer)
                        assert_witness(self, source, target, answer.unitary)
                        css = to_css(source)
                        self.assertEqual(css is None, to_css(target) is None)
                        if css:
                            self.assertEqual(css.target.k, source.k)
                            self.assertEqual(len(css.checks), source.rank)
                            self.assertTrue(all(not row.x or not row.z for row in css.checks))
                            assert_witness(self, source, css.target, css.unitary)
                        known_css = random_code(rng, n, rank, css=True)
                        scrambled = random_local(rng, n).conjugate_clifford(known_css)
                        result = to_css(scrambled)
                        self.assertIsNotNone(result)
                        assert_witness(self, scrambled, result.target, result.unitary)

    def test_purification_and_graph_signs(self):
        rng = random.Random(62378)
        for n in range(1, 4):
            for rank in range(n + 1):
                source = random_code(rng, n, rank)
                pure = canonical_purification(source)
                vector = density(source).reshape(-1, order="F") * (2 ** (source.k / 2))
                np.testing.assert_allclose(density(pure), np.outer(vector, vector.conj()), atol=1e-12)
                np.testing.assert_allclose(density(marginal(pure, range(n))), density(source))
                graph, unitary = graph_conversion(pure)
                assert_witness(self, pure, graph_code(graph), unitary)

    def test_negative_components_and_anchor(self):
        wheel = [sum(1 << j for j in range(1, 6))]
        wheel += [(1 << 0) | (1 << (1 + (i - 1) % 5)) | (1 << (1 + (i + 1) % 5))
                  for i in range(5)]
        self.assertIsNone(to_css(graph_code(wheel)))
        self.assertIsNone(to_css(graph_code(wheel + [0])))
        first = StabilizerCode.from_paulis(["XXI", "ZZI", "IIX"])
        second = StabilizerCode.from_paulis(["IXX", "IZZ", "XII"])
        self.assertIsNone(lu_equivalence(first, second))
        self.assertIsNone(lu_equivalence(first, StabilizerCode(3, ())))

    def test_cli(self):
        root = Path(__file__).resolve().parents[1]
        env = dict(__import__("os").environ, PYTHONDONTWRITEBYTECODE="1")
        result = subprocess.run([sys.executable, "-B", "-m", "lu_css", "to-css",
                                 str(root / "examples/triangle.json")],
                                cwd=root, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(json.loads(result.stdout)["convertible"])
        result = subprocess.run([sys.executable, "-B", "-m", "lu_css", "to-css", "absent.json"],
                                cwd=root, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
