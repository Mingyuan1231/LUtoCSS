"""Graph conversion, complete supported spaces, and fixed-cover geometry."""
from fractions import Fraction

from ._binary import bits, insert, kernel, unpack
from .gates import Gate, H, S, LocalUnitary, conjugate


def graph_conversion(code):
    """Return a positive graph adjacency and the LC from a pure signed input."""
    if code.rank != code.n:
        raise ValueError("Graph conversion requires a pure stabilizer state")
    n, rows = code.n, list(code.generators)
    words = [[] for _ in range(n)]

    def apply(gate, i):
        rows[:] = [conjugate(row, gate, i) for row in rows]
        words[i].append(gate)

    for i in range(n):
        if not any((row.x >> i) & 1 for row in rows[i:]):
            apply(H, i)
        p = next(j for j in range(i, n) if (rows[j].x >> i) & 1)
        rows[i], rows[p] = rows[p], rows[i]
        for j in range(n):
            if j != i and (rows[j].x >> i) & 1:
                rows[j] = rows[j] * rows[i]
    for i in range(n):
        if (rows[i].z >> i) & 1:
            apply(S, i)
        if rows[i].sign:
            apply(Gate("Z", 1), i)
    graph = [row.z for row in rows]
    return graph, LocalUnitary(tuple(tuple(word) for word in words))


def components(graph):
    remaining = (1 << len(graph)) - 1
    result = []
    while remaining:
        start = (remaining & -remaining).bit_length() - 1
        seen, queue = 1 << start, [start]
        for v in queue:
            new = graph[v] & ~seen
            seen |= new
            queue.extend(bits(new))
        result.append(tuple(bits(seen)))
        remaining &= ~seen
    return result


def induced(graph, vertices):
    return [sum(((graph[v] >> w) & 1) << j for j, w in enumerate(vertices))
            for v in vertices]


def odd(graph, x):
    z = 0
    for v in bits(x):
        z ^= graph[v]
    return z


def supported_basis(graph, support):
    outside = [v for v in range(len(graph)) if not (support >> v) & 1]
    constraints = [1 << v for v in outside] + [graph[v] for v in outside]
    return [(x, odd(graph, x)) for x in kernel(constraints, len(graph))]


def nonzero_labels(basis):
    yield from basis
    if len(basis) == 2:
        yield basis[0][0] ^ basis[1][0], basis[0][1] ^ basis[1][1]


def minimal_test(graph, support):
    basis = supported_basis(graph, support)
    yes = 0 < len(basis) <= 2 and all(x | z == support for x, z in nonzero_labels(basis))
    return yes, basis


def partner(graph, full):
    pivots, selected = {}, 0
    for v in range(len(graph)):
        if not (full >> v) & 1 and insert(pivots, graph[v] & full):
            selected |= 1 << v
    return selected if len(pivots) == full.bit_count() else None


def fast_cover(graph):
    """Retain the full-cut-rank working set across extractions (Appendix E.B)."""
    full = covered = 0
    cover = []
    for a in range(len(graph)):
        if (covered >> a) & 1:
            continue
        if (full >> a) & 1:
            full = partner(graph, full)
        while True:
            enlarged = full | (1 << a)
            opposite = partner(graph, enlarged)
            if opposite is None:
                break
            full = opposite
        basis = supported_basis(graph, enlarged)
        support = min((x | z for x, z in nonzero_labels(basis)),
                      key=lambda s: (s.bit_count(), s))
        cover.append((support, supported_basis(graph, support)))
        covered |= support
    return cover


def types_from_cover(cover, n):
    axes = [0] * n
    for support, basis in cover:
        for x, z in basis:
            xbits, zbits = unpack(x, n), unpack(z, n)
            for v in bits(support):
                axis = xbits[v] + 2 * zbits[v]
                if axis:
                    axes[v] |= 1 << axis
    # 1=X, 2=Z, 3=Y, 0=perpendicular. The full basis is essential.
    return [a.bit_length() - 1 if a.bit_count() == 1 else 0 for a in axes]


def local_complement(graph, vertex):
    out = list(graph)
    for v in bits(graph[vertex]):
        out[v] ^= graph[vertex] & ~(1 << v)
    return out


def geometry(original):
    """Algorithm 1: fixed cover, strictly decreasing 2|Y|+|X| potential."""
    graph = list(original)
    n = len(graph)
    cover = fast_cover(graph)
    words = [[] for _ in range(n)]

    def lc(v):
        neighbors = graph[v]
        for j, (support, basis) in enumerate(cover):
            cover[j] = (support, [(x ^ (((z >> v) & 1) << v), z ^ (x & neighbors))
                                  for x, z in basis])
        # exp(-i*pi*X/4) at v; exp(+i*pi*Z/4) at old neighbors,
        # expressed with diag(1,exp(i*theta)) rotations up to global phase.
        words[v].append(Gate("X", Fraction(1, 2)))
        for w in bits(neighbors):
            words[w].append(Gate("Z", Fraction(-1, 2)))
        graph[:] = local_complement(graph, v)

    def edge(types, first, second):
        return next(((v, w) for v in range(n) if types[v] == first
                     for w in bits(graph[v]) if types[w] == second), None)

    while True:
        types = types_from_cover(cover, n)
        if (pair := edge(types, 1, 1)) is not None:
            v, w = pair
            lc(v)
            lc(w)
            lc(v)
        elif (pair := edge(types, 1, 3)) is not None:
            lc(pair[0])
        elif 3 in types:
            lc(types.index(3))
        elif (pair := edge(types, 1, 0)) is not None:
            v, w = pair
            lc(v)
            lc(w)
            lc(v)
        else:
            return graph, cover, types, LocalUnitary(tuple(tuple(w) for w in words))
