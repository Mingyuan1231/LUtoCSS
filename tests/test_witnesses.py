"""Exact Pauli, Clifford, edge-image, and exported-witness checks."""
from fractions import Fraction
from itertools import combinations, product
import random
import unittest

import numpy as np

from examples.seed_codes import seed_code
from lu_css import Gate, LocalUnitary, Pauli, StabilizerCode, lu_equivalence, to_css
from lu_css._binary import bits, pack, unpack
from lu_css._modular import edge_space, incidence_basis
from lu_css.gates import H, S, _CLIFFORDS, clifford_lift
from lu_css.pauli import canonical_purification
from .exact_oracles import apply_monomial, fixes_state, monomial_action, seed_basis
from .helpers import assert_witness, density, pauli_matrix, random_code, random_local, unitary_matrix
from .test_algebra import group_equal


class WitnessTests(unittest.TestCase):
    def test_complete_small_edge_images_and_preimages(self):
        rng = random.Random(8397)
        for _ in range(32):
            p, t = rng.randrange(4), rng.randrange(2, 6)
            n = p + t
            q = 1 << n.bit_length()
            incidence = [[rng.randrange(2) for _ in range(p)] for _ in range(t)]
            graph = [0] * n
            for i, row in enumerate(incidence, p):
                for x, entry in enumerate(row):
                    if entry:
                        graph[i] |= 1 << x
                        graph[x] |= 1 << i
            constraints = [[(2 if size == 2 else 1 << (size - 2))
                            * all(incidence[v][x] for v in subset) for x in range(p)]
                           for size in range(2, min(t, n.bit_length() + 1) + 1)
                           for subset in combinations(range(t), size)]
            def valid(vector):
                return all(sum(a * b for a, b in zip(row, vector)) % q == 0 for row in constraints)
            def image(vector):
                out = [0] * n
                for a, b in combinations(range(t), 2):
                    count = sum(vector[x] for x in range(p) if incidence[a][x] and incidence[b][x])
                    self.assertEqual(count % (q // 2), 0)
                    if count // (q // 2) % 2:
                        out[p + a] |= 1 << (p + b)
                        out[p + b] |= 1 << (p + a)
                return tuple(out)
            expected = {image(vector) for vector in product(range(q), repeat=p) if valid(vector)}
            edges, preimages, centers, actual_q = edge_space(graph, [1] * p + [2] * t)
            self.assertEqual(centers, list(range(p)))
            self.assertEqual(actual_q, q)
            span = {(0,) * n}
            for edge, preimage in zip(edges, preimages):
                self.assertTrue(valid(preimage))
                self.assertEqual(image(preimage), tuple(edge))
                span |= {tuple(a ^ b for a, b in zip(old, edge)) for old in span}
            self.assertEqual(span, expected)

    def test_quartic_constraint_is_not_lost(self):
        columns = list(product(range(2), repeat=4))
        incidence = [[column[i] for column in columns] for i in range(4)]
        alternating = [(-1) ** sum(column) for column in columns]
        for size in (2, 3):
            for subset in combinations(range(4), size):
                self.assertEqual(sum(2 * s * all(column[i] for i in subset)
                                     for s, column in zip(alternating, columns)) % 8, 0)
        self.assertEqual(sum(4 * s * all(column) for s, column in zip(alternating, columns)) % 8, 4)
        compressed = incidence_basis(incidence, 16, 3)
        self.assertTrue(any(sum(a * b for a, b in zip(row, alternating)) % 8 for row in compressed))

    def test_wide_bit_packing(self):
        rng = random.Random(451)
        for width in (0, 1, 7, 8, 9, 63, 64, 65, 1000, 10000):
            values = [rng.randrange(2) for _ in range(width)]
            value = pack(values)
            self.assertEqual(unpack(value, width), values)
            self.assertEqual(list(bits(value)), [i for i, bit in enumerate(values) if bit])

    def test_all_two_qubit_pauli_products(self):
        rows = [Pauli(x, z, phase) for x in range(4) for z in range(4) for phase in range(4)]
        matrices = [pauli_matrix(row, 2) for row in rows]
        for a, first in enumerate(rows):
            for b, second in enumerate(rows):
                np.testing.assert_array_equal(pauli_matrix(first * second, 2), matrices[a] @ matrices[b])

    def test_six_manuscript_lifts_and_clifford_compression(self):
        # Appendix A table, including the signs beyond the binary action.
        cases = [((1, 0, 0, 1), "X", "Z"), ((0, 1, 1, 0), "Z", "X"),
                 ((1, 1, 0, 1), "Y", "Z"), ((1, 1, 1, 0), "-Y", "X"),
                 ((0, 1, 1, 1), "Z", "Y"), ((1, 0, 1, 1), "X", "-Y")]
        for block, xword, zword in cases:
            u = unitary_matrix(LocalUnitary((clifford_lift(block),)))
            for before, after in (("X", xword), ("Z", zword)):
                np.testing.assert_allclose(u @ pauli_matrix(Pauli.from_word(before), 1) @ u.conj().T,
                                           pauli_matrix(Pauli.from_word(after), 1), atol=1e-14)
        self.assertEqual(len(_CLIFFORDS), 24)
        for first, second in product(_CLIFFORDS.values(), repeat=2):
            a, b = LocalUnitary((first,)), LocalUnitary((second,))
            matrix = unitary_matrix(a.then(b))
            expected = unitary_matrix(b) @ unitary_matrix(a)
            # Compare conjugation to ignore the allowed scalar global phase.
            for row in (Pauli(1, 0), Pauli(0, 1), Pauli(1, 1, 1)):
                p = pauli_matrix(row, 1)
                np.testing.assert_allclose(matrix @ p @ matrix.conj().T,
                                           expected @ p @ expected.conj().T, atol=1e-14)
        word = LocalUnitary(((H, Gate("Z", Fraction(3, 8)), S, H),))
        np.testing.assert_allclose(unitary_matrix(word.inverse()) @ unitary_matrix(word),
                                   np.eye(2), atol=1e-14)

    def test_signed_basis_invariance(self):
        rng = random.Random(803)
        for n in range(1, 6):
            for rank in range(n + 1):
                source = random_code(rng, n, rank)
                rows = list(source.generators)
                for _ in range(4 * rank):
                    if rank > 1:
                        a, b = rng.sample(range(rank), 2)
                        rows[a] = rows[a] * rows[b]
                rows += [Pauli(0, 0)] + rows[:]
                rng.shuffle(rows)
                changed = StabilizerCode(n, tuple(rows))
                self.assertTrue(group_equal(source, changed))
                self.assertTrue(group_equal(canonical_purification(source), canonical_purification(changed)))
                target = random_local(rng, n).conjugate_clifford(source)
                pair = lu_equivalence(changed, target)
                self.assertIsNotNone(pair)
                assert_witness(self, changed, target, pair.unitary)
                css = to_css(changed)
                self.assertEqual(css is None, to_css(source) is None)
                if css:
                    assert_witness(self, source, css.target, css.unitary)
                if rank:
                    bad = source.generators[0]
                    with self.assertRaises(ValueError):
                        StabilizerCode(n, changed.generators + (Pauli(bad.x, bad.z, bad.phase + 2),))

    def test_explicit_y_conjugation_and_marginal(self):
        for words in (("-Y",), ("YXI", "-IIZ"), ("YY",), ("-XYZ",)):
            source = StabilizerCode.from_paulis(words)
            pure = canonical_purification(source)
            vector = density(source).reshape(-1, order="F") * 2 ** (source.k / 2)
            np.testing.assert_allclose(density(pure), np.outer(vector, vector.conj()), atol=1e-14)
            result = to_css(source)
            self.assertIsNotNone(result)
            assert_witness(self, source, result.target, result.unitary)

    def test_exported_seed_witnesses_on_complete_logical_bases(self):
        # Evaluate actual exported gates, independent of geometry, affine
        # solutions, graph identities, and production gate matrix routines.
        for n in (27, 30, 34):
            source, known_target = seed_code(n)
            basis = list(seed_basis(n))
            self.assertEqual(len(basis), 1 << source.k)
            self.assertEqual(len(set().union(*(set(state) for state in basis))), 64 * len(basis))
            source_rows = [(g.x, g.z, g.phase) for g in source.generators]
            for state in basis:
                self.assertTrue(fixes_state(source_rows, state))
            for css in (False, True):
                with self.subTest(n=n, css=css):
                    result = to_css(source) if css else lu_equivalence(source, known_target)
                    self.assertIsNotNone(result)
                    target = result.target if css else known_target
                    self.assertEqual(target.k, source.k)
                    action = monomial_action(result.unitary.gates, post_h=css)
                    # Conjugate target checks by H^n explicitly, not through
                    # the production Clifford conjugation implementation.
                    target_rows = [(g.z, g.x, (g.phase + 2 * (g.x & g.z).bit_count()) % 4)
                                   if css else (g.x, g.z, g.phase) for g in target.generators]
                    for state in basis:
                        image = apply_monomial(action, state)
                        self.assertTrue(fixes_state(target_rows, image))


if __name__ == "__main__":
    unittest.main()
