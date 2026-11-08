"""Exact large-example checks without constructing 2**68-dimensional vectors.

Each returned transformation is checked as Clifford / diagonal / Clifford.
For the diagonal step, enumerate the full computational support after H on
the independent X-type vertices: at most 2**17 assignments in these cases.
This validates complex phases by integer congruences, not tolerances.
"""
from itertools import combinations, product
import unittest

from examples.seed_codes import graph_pair, seed_code
from lu_css import LocalUnitary, Pauli, StabilizerCode, lu_equivalence, to_css
from lu_css._binary import kernel, solve
from lu_css._graph import components, geometry, graph_conversion, induced
from lu_css._modular import edge_space
from lu_css._solver import (change_graph, css_affine, pair_affine, pair_lift,
                            phase_witness, projector_lift)
from lu_css._graph import minimal_test, types_from_cover
from lu_css.pauli import canonical_purification, marginal
from .helpers import graph_code
from .test_algebra import group_equal


def check_phase_identity(test, graph, changed, types, unitary, q):
    centers = [v for v, kind in enumerate(types) if kind == 1]
    outside = [v for v, kind in enumerate(types) if kind != 1]
    test.assertLessEqual(len(outside), 17)
    coefficients = []
    for v, word in enumerate(unitary.gates):
        test.assertLessEqual(len(word), 1)
        if word:
            test.assertEqual(word[0].kind, "X" if v in centers else "Z")
            value = word[0].angle * q
            test.assertEqual(value.denominator, 1)
            coefficients.append(int(value))
        else:
            coefficients.append(0)
    masks = [sum(((graph[x] >> v) & 1) << j for j, v in enumerate(outside)) for x in centers]
    changed_edges = [(i, j) for i, a in enumerate(outside) for j, b in enumerate(outside)
                     if i < j and (graph[a] ^ changed[a]) >> b & 1]
    for assignment in range(1 << len(outside)):
        phase = sum(coefficients[x] * ((mask & assignment).bit_count() & 1)
                    for x, mask in zip(centers, masks))
        phase += sum(coefficients[v] for j, v in enumerate(outside) if assignment >> j & 1)
        expected = q * sum(1 for i, j in changed_edges if assignment >> i & 1 and assignment >> j & 1)
        if (phase - expected) % (2 * q):
            test.fail(f"Incorrect non-Clifford phase at assignment {assignment}")


def check_conversion_path(test, source, pair_target=None):
    pure = source if not source.k else canonical_purification(source)
    original, initial = graph_conversion(pure)
    test.assertTrue(group_equal(initial.conjugate_clifford(pure), graph_code(original)))
    if pair_target is not None:
        target_pure = pair_target if not source.k else canonical_purification(pair_target)
        target_graph, target_initial = graph_conversion(target_pure)
        test.assertTrue(group_equal(target_initial.conjugate_clifford(target_pure), graph_code(target_graph)))
    words, rows = [()] * pure.n, []
    for vertices in components(original):
        g0 = induced(original, vertices)
        graph, cover, types, first = geometry(g0)
        test.assertTrue(group_equal(first.conjugate_clifford(graph_code(g0)), graph_code(graph)))
        edges, preimages, centers, q = edge_space(graph, types)
        if pair_target is None:
            solution = css_affine(graph, types, edges)
            test.assertIsNotNone(solution)
            epsilon = solution >> (2 * len(graph))
        else:
            peer_graph = induced(target_graph, vertices)
            peer_cover = [(support, minimal_test(peer_graph, support)[1]) for support, _ in cover]
            peer_types = types_from_cover(peer_cover, len(graph))
            solution = pair_affine(graph, peer_graph, types, peer_types, edges)
            test.assertIsNotNone(solution)
            epsilon = solution >> (4 * len(graph))
        changed = change_graph(graph, edges, epsilon)
        phase = phase_witness(graph, types, preimages, centers, q, epsilon)
        check_phase_identity(test, graph, changed, types, phase, q)
        final = (projector_lift(changed, solution) if pair_target is None
                 else pair_lift(changed, peer_graph, solution))
        target = final.conjugate_clifford(graph_code(changed))
        if pair_target is None:
            test.assertIsNotNone(target.pure_checks())
        else:
            test.assertTrue(group_equal(target, graph_code(peer_graph)))
        local = first.then(phase).then(final)
        for i, v in enumerate(vertices):
            words[v] = local.gates[i]
        for row in target.generators:
            x = sum(((row.x >> i) & 1) << v for i, v in enumerate(vertices))
            z = sum(((row.z >> i) & 1) << v for i, v in enumerate(vertices))
            rows.append(Pauli(x, z, row.phase))
    complete = initial.then(LocalUnitary(tuple(words)))
    if pair_target is None:
        answer = to_css(source)
        expected_target = StabilizerCode(pure.n, tuple(rows))
        if source.k:
            expected_target = marginal(expected_target, range(source.n))
        test.assertTrue(group_equal(answer.target, expected_target))
        test.assertEqual(answer.target.k, source.k)
    else:
        answer = lu_equivalence(source, pair_target)
        complete = complete.then(target_initial.inverse())
    test.assertIsNotNone(answer)
    test.assertEqual(answer.unitary, complete.restrict(range(source.n)))
    test.assertTrue(any(not gate.is_clifford for word in answer.unitary.gates for gate in word))


def has_affine_projection(code):
    """Necessary LC-to-CSS condition on general code spaces, without purification."""
    n = code.n
    labels = [row.x | (row.z << n) for row in code.generators]
    annihilator = kernel(labels, 2 * n)
    mask = (1 << n) - 1
    equations = []
    for row in code.generators:
        x, z = row.x, row.z
        for h in annihilator:
            hx, hz = h & mask, h >> n
            equations.append((x & hx) ^ (z & hz) | ((x & hz) << n)
                             | ((z & hx) << (2 * n)) | (((z & hz).bit_count() & 1) << (3 * n)))
    return solve(equations, 3 * n) is not None


class SeedTests(unittest.TestCase):
    def test_nonclifford_graph_pair(self):
        source, target = graph_pair()
        check_conversion_path(self, source)
        check_conversion_path(self, source, target)

    def test_three_code_examples_and_witnesses(self):
        for n, k in ((27, 1), (30, 2), (34, 5)):
            with self.subTest(n=n):
                source, target = seed_code(n)
                self.assertEqual((source.k, target.k), (k, k))
                self.assertIsNotNone(target.pure_checks())
                self.assertFalse(has_affine_projection(source))
                check_conversion_path(self, source)
                check_conversion_path(self, source, target)

    def test_seed_distances(self):
        for n in (27, 30, 34):
            for code in seed_code(n):
                for weight in (1, 2):
                    for support in combinations(range(n), weight):
                        for axes in product((1, 2, 3), repeat=weight):
                            x = sum(1 << i for i, axis in zip(support, axes) if axis & 1)
                            z = sum(1 << i for i, axis in zip(support, axes) if axis & 2)
                            row = Pauli(x, z, (x & z).bit_count())
                            self.assertFalse(all(row.commutes(g) for g in code.generators))
                logical = Pauli(0, (1 << 4) | (1 << 6) | (1 << 21))
                self.assertTrue(all(logical.commutes(g) for g in code.generators))
                # A commuting independent row proves a weight-three logical operator.
                self.assertEqual(StabilizerCode(n, code.generators + (logical,)).rank, code.rank + 1)


if __name__ == "__main__":
    unittest.main()
