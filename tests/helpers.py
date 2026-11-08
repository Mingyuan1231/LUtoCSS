"""Small exponential oracles, deliberately outside the production package."""
from itertools import combinations

import numpy as np

from lu_css import Gate, LocalUnitary, Pauli, StabilizerCode
from lu_css.gates import H, S


def pauli_matrix(row, n):
    result = np.zeros((1 << n, 1 << n), dtype=complex)
    for j in range(1 << n):
        result[j ^ row.x, j] = 1j ** row.phase * (-1) ** ((row.z & j).bit_count())
    return result


def density(code):
    value = np.eye(1 << code.n, dtype=complex) / (1 << code.n)
    for row in code.generators:
        value = value + pauli_matrix(row, code.n) @ value
    return value


def unitary_matrix(unitary):
    value = np.ones((1, 1), dtype=complex)
    for matrix in reversed(unitary.matrices()):
        value = np.kron(value, matrix)
    return value


def assert_witness(test, source, target, unitary):
    u = unitary_matrix(unitary)
    np.testing.assert_allclose(u @ density(source) @ u.conj().T,
                               density(target), atol=2e-12, rtol=0)
    test.assertEqual(len(unitary.gates), source.n)


def random_code(rng, n, rank, css=False):
    rows = [Pauli(1 << i, 0, 2 * rng.randrange(2)) if css and i % 2
            else Pauli(0, 1 << i, 2 * rng.randrange(2)) for i in range(rank)]
    for _ in range(6 * n):
        a = rng.randrange(n)
        if n > 1 and (css or rng.randrange(3) == 0):
            b = rng.choice([v for v in range(n) if v != a])
            rows = [Pauli(row.x ^ (((row.x >> a) & 1) << b),
                          row.z ^ (((row.z >> b) & 1) << a), row.phase) for row in rows]
        elif not css:
            if rng.randrange(2):
                rows = [row.h(a) for row in rows]
            else:
                rows = [row.s(a) for row in rows]
    return StabilizerCode(n, tuple(rows))


def random_local(rng, n):
    return LocalUnitary(tuple(tuple(rng.choice((H, S, Gate("X", 1), Gate("Z", 1)))
                                    for _ in range(rng.randrange(8))) for _ in range(n)))


def adjacency(n, mask):
    graph = [0] * n
    for j, (a, b) in enumerate(combinations(range(n), 2)):
        if mask >> j & 1:
            graph[a] |= 1 << b
            graph[b] |= 1 << a
    return graph


def graph_code(graph):
    return StabilizerCode(len(graph), tuple(Pauli(1 << i, row) for i, row in enumerate(graph)))


def is_bipartite(graph):
    colors = {}
    for start in range(len(graph)):
        if start in colors:
            continue
        colors[start] = 0
        queue = [start]
        for v in queue:
            for w in range(len(graph)):
                if not graph[v] >> w & 1:
                    continue
                if w in colors:
                    if colors[w] == colors[v]:
                        return False
                else:
                    colors[w] = 1 - colors[v]
                    queue.append(w)
    return True


def complement(graph, v):
    # Independent matrix-entry definition, not the packed production routine.
    return tuple(sum(((graph[i] >> j & 1) ^ int(i != j and graph[v] >> i & 1
                                               and graph[v] >> j & 1)) << j
                     for j in range(len(graph))) for i in range(len(graph)))


def orbit_partition(n):
    owners, css = {}, []
    for mask in range(1 << (n * (n - 1) // 2)):
        graph = tuple(adjacency(n, mask))
        if graph in owners:
            continue
        index = len(css)
        queue = [graph]
        owners[graph] = index
        for old in queue:
            for v in range(n):
                new = complement(old, v)
                if new not in owners:
                    owners[new] = index
                    queue.append(new)
        css.append(any(is_bipartite(old) for old in queue))
    return owners, css
