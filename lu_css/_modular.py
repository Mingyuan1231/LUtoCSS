"""Power-of-two module reduction and the polynomial incidence closure."""
from itertools import combinations

from ._binary import bits, unpack


def diagonalize(rows, width, modulus):
    """Return a row-module basis in original coordinates and its right kernel.

    Column operations track V and V^-1. Restoring the original coordinates
    before Hadamard multiplication is essential to the incidence closure.
    Nonunit pivots produce torsion kernel generators, not just free columns.
    """
    q, m = modulus, width
    a = [[x % q for x in row] for row in rows]
    v = [[int(i == j) for j in range(m)] for i in range(m)]
    vi = [row[:] for row in v]
    k = 0
    while k < min(len(a), m):
        choice = min(((x & -x, i, j) for i in range(k, len(a))
                      for j in range(k, m) if (x := a[i][j])), default=None)
        if choice is None:
            break
        _, i, j = choice
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        for row in v:
            row[k], row[j] = row[j], row[k]
        vi[k], vi[j] = vi[j], vi[k]
        sigma = a[k][k] & -a[k][k]
        scale = pow(a[k][k] // sigma, -1, q)
        a[k] = [x * scale % q for x in a[k]]
        for i in range(k + 1, len(a)):
            factor = a[i][k] // sigma
            a[i] = [(x - factor * y) % q for x, y in zip(a[i], a[k])]
        for j in range(k + 1, m):
            factor = a[k][j] // sigma
            for row in a:
                row[j] = (row[j] - factor * row[k]) % q
            for row in v:
                row[j] = (row[j] - factor * row[k]) % q
            vi[k] = [(x + factor * y) % q for x, y in zip(vi[k], vi[j])]
        k += 1
    pivots = [a[i][i] for i in range(k)]
    basis = [[pivots[i] * x % q for x in vi[i]] for i in range(k)]
    kernel = []
    for j in range(m):
        multiplier = q // pivots[j] if j < k else 1
        vector = tuple(multiplier * v[i][j] % q for i in range(m))
        if any(vector):
            kernel.append(vector)
    return basis, kernel


def incidence_basis(incidence, width, level):
    """Pair-first seeds and weighted closure; never enumerate higher subsets."""
    q = 1 << level
    pairs = [[2 * x * y for x, y in zip(a, b)]
             for a, b in combinations(incidence, 2)]
    pair_basis = diagonalize(pairs, width, q)[0]
    seeds = pair_basis + [[x * y % q for x, y in zip(row, mask)]
                          for mask in incidence for row in pair_basis]
    basis = diagonalize(seeds, width, q)[0]
    for _ in range(max(0, min(level - 2, len(incidence) - 3))):
        rows = basis + [[2 * x * y % q for x, y in zip(row, mask)]
                        for mask in incidence for row in basis]
        basis = diagonalize(rows, width, q)[0]
    return basis


def edge_space(graph, types):
    """Binary edge-image basis with a modular multiplicity preimage per row."""
    n = len(graph)
    centers = [v for v in range(n) if types[v] == 1]
    outside = [v for v in range(n) if types[v] != 1]
    level = max(1, n.bit_length())
    q = 1 << level
    if not centers:
        return [], [], centers, q
    # Extract adjacency entries once. Shifting N-bit rows inside the
    # kernel-generator / pair / center loop would add an unwanted N factor.
    adjacency_bits = [unpack(row, n) for row in graph]
    by_vertex = [[row[x] for x in centers] for row in adjacency_bits]
    incidence = [by_vertex[v] for v in outside]
    module = incidence_basis(incidence, len(centers), level)
    generators = diagonalize(module, len(centers), q)[1]
    pairs = list(combinations(range(n), 2))
    byte_length = (len(pairs) + 7) // 8
    pivots = {}
    for vector in generators:
        packed = bytearray(byte_length)
        for j, (a, b) in enumerate(pairs):
            count = sum(s for s, ax, bx in zip(vector, by_vertex[a], by_vertex[b]) if ax and bx)
            if count % (q // 2):
                raise ArithmeticError("Illegal multiplicity from incidence kernel")
            packed[j // 8] |= ((count // (q // 2)) & 1) << (j % 8)
        # Assemble the O(N^2)-bit row once, rather than copying it per edge.
        image = int.from_bytes(packed, "little")
        while image:
            pivot = image.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (image, vector)
                break
            old_image, old_vector = pivots[pivot]
            image ^= old_image
            vector = tuple((x + y) % q for x, y in zip(vector, old_vector))
    edges, preimages = [], []
    for pivot in sorted(pivots):
        image, vector = pivots[pivot]
        adjacency = [0] * n
        for j in bits(image):
            a, b = pairs[j]
            adjacency[a] |= 1 << b
            adjacency[b] |= 1 << a
        edges.append(adjacency)
        preimages.append(vector)
    return edges, preimages, centers, q
