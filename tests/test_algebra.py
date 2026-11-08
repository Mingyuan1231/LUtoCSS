from itertools import combinations, product
import random
import unittest

from lu_css import lu_equivalence, to_css
from lu_css._binary import kernel, solve
from lu_css._graph import geometry, minimal_test
from lu_css._modular import diagonalize, incidence_basis
from .helpers import graph_code, orbit_partition


def modular_span(rows, width, q):
    result = {(0,) * width}
    for row in rows:
        result = {tuple((x + c * y) % q for x, y in zip(old, row))
                  for old in result for c in range(q)}
    return result


def group_equal(first, second):
    if first.n != second.n or first.rank != second.rank:
        return False
    pivots = {(row.x | (row.z << first.n)).bit_length() - 1: row
              for row in second.generators}
    for row in first.generators:
        while row.x or row.z:
            pivot = (row.x | (row.z << first.n)).bit_length() - 1
            if pivot not in pivots:
                return False
            row = row * pivots[pivot]
        if row.phase:
            return False
    return True


class AlgebraTests(unittest.TestCase):
    def test_binary_elimination_against_enumeration(self):
        rng = random.Random(1003)
        for width in range(7):
            for _ in range(40):
                rows = [rng.randrange(1 << (width + 1)) for _ in range(rng.randrange(10))]
                mask = (1 << width) - 1
                expected = [s for s in range(1 << width)
                            if all(((row & s).bit_count() & 1) == row >> width for row in rows)]
                actual = solve(rows, width)
                self.assertEqual(actual is None, not expected)
                if actual is not None:
                    self.assertIn(actual, expected)
                homogeneous = [row & mask for row in rows]
                basis = kernel(homogeneous, width)
                span = {0}
                for row in basis:
                    span |= {old ^ row for old in span}
                self.assertEqual(span, {s for s in range(1 << width)
                                        if all(not ((s & row).bit_count() & 1) for row in homogeneous)})

    def test_modular_kernel_and_original_coordinates(self):
        rng = random.Random(23971)
        for q in (2, 4, 8):
            for width in range(4):
                for _ in range(25):
                    rows = [[rng.randrange(q) for _ in range(width)]
                            for _ in range(rng.randrange(5))]
                    basis, null = diagonalize(rows, width, q)
                    self.assertEqual(modular_span(basis, width, q), modular_span(rows, width, q))
                    expected = {s for s in product(range(q), repeat=width)
                                if all(sum(x * y for x, y in zip(s, row)) % q == 0 for row in rows)}
                    self.assertEqual(modular_span(null, width, q), expected)

    def test_incidence_closure_against_literal_constraints(self):
        rng = random.Random(129)
        for _ in range(100):
            width, t, level = rng.randrange(4), rng.randrange(7), rng.randrange(1, 5)
            q = 1 << level
            incidence = [[rng.randrange(2) for _ in range(width)] for _ in range(t)]
            literal = [[(2 if size == 2 else 1 << (size - 2))
                        * all(incidence[i][j] for i in subset) % q for j in range(width)]
                       for size in range(2, min(t, level + 1) + 1)
                       for subset in combinations(range(t), size)]
            compressed = incidence_basis(incidence, width, level)
            self.assertLessEqual(len(compressed), width)
            # Full kernel enumeration is independent of the module reducer.
            expected = {s for s in product(range(q), repeat=width)
                        if all(sum(x * y for x, y in zip(s, row)) % q == 0 for row in literal)}
            actual = {s for s in product(range(q), repeat=width)
                      if all(sum(x * y for x, y in zip(s, row)) % q == 0 for row in compressed)}
            self.assertEqual(actual, expected)
        # At level three, pair/triple constraints alone miss this quartic row.
        cube = list(product(range(2), repeat=4))
        incidence = [[column[i] for column in cube] for i in range(4)]
        compressed = incidence_basis(incidence, 16, 3)
        quartic = [4 * all(column) for column in cube]
        for s in diagonalize(compressed, 16, 8)[1]:
            self.assertEqual(sum(x * y for x, y in zip(s, quartic)) % 8, 0)

    def test_exhaustive_small_graphs(self):
        for n in range(1, 6):
            owners, css = orbit_partition(n)
            representatives = {}
            for graph, index in owners.items():
                representatives.setdefault(index, graph)
            for graph, index in owners.items():
                code = graph_code(graph)
                result = to_css(code)
                self.assertEqual(result is not None, css[index], (n, graph))
                if result:
                    self.assertTrue(group_equal(result.unitary.conjugate_clifford(code), result.target))
                prepared, cover, types, unitary = geometry(graph) if n >= 3 else (None,) * 4
                if prepared is not None:
                    self.assertTrue(group_equal(unitary.conjugate_clifford(code), graph_code(prepared)))
                    self.assertNotIn(3, types)
                    self.assertTrue(all(types[w] == 2 for v in range(n) if types[v] == 1
                                        for w in range(n) if prepared[v] >> w & 1))
                    for support, basis in cover:
                        yes, actual = minimal_test(prepared, support)
                        self.assertTrue(yes)
                        self.assertEqual(len(actual), len(basis))
                peer = graph_code(representatives[index])
                witness = lu_equivalence(code, peer)
                self.assertIsNotNone(witness)
                self.assertTrue(group_equal(witness.unitary.conjugate_clifford(code), peer))
                if len(css) > 1:
                    self.assertIsNone(lu_equivalence(code, graph_code(representatives[(index + 1) % len(css)])))

    def test_all_graph_pairs_through_four_vertices(self):
        for n in range(1, 5):
            owners, _ = orbit_partition(n)
            for a, aindex in owners.items():
                for b, bindex in owners.items():
                    source, target = graph_code(a), graph_code(b)
                    result = lu_equivalence(source, target)
                    self.assertEqual(result is not None, aindex == bindex)
                    if result:
                        self.assertTrue(group_equal(result.unitary.conjugate_clifford(source), target))


if __name__ == "__main__":
    unittest.main()
