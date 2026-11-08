"""The two constructive algorithms on signed states and arbitrary-k codes."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product as cartesian_product

from ._binary import bits, pack, solve, unpack
from ._graph import (components, geometry, graph_conversion, induced,
                     minimal_test, odd, types_from_cover)
from ._modular import edge_space
from .gates import Gate, H, LocalUnitary, clifford_lift
from .pauli import Pauli, StabilizerCode, canonical_purification, marginal


@dataclass(frozen=True)
class LUResult:
    """Witness U with U Pi_source U^dagger = Pi_target."""
    unitary: LocalUnitary

    def to_dict(self):
        return {"equivalent": True, "unitary": self.unitary.to_dict()}


@dataclass(frozen=True)
class CSSResult:
    """Witness U and independent signed pure-X / pure-Z target checks."""
    unitary: LocalUnitary
    target: StabilizerCode
    checks: tuple[Pauli, ...]

    @property
    def x_checks(self):
        return tuple(row for row in self.checks if row.x)

    @property
    def z_checks(self):
        return tuple(row for row in self.checks if row.z)

    def to_dict(self):
        return {"convertible": True, "target": self.target.to_dict(),
                "x_checks": [row.to_word(self.target.n) for row in self.x_checks],
                "z_checks": [row.to_word(self.target.n) for row in self.z_checks],
                "unitary": self.unitary.to_dict()}


def graph_code(graph):
    return StabilizerCode(len(graph), tuple(Pauli(1 << i, row)
                                           for i, row in enumerate(graph)))


def change_graph(graph, edges, epsilon):
    changed = list(graph)
    for t in bits(epsilon):
        changed = [a ^ b for a, b in zip(changed, edges[t])]
    return changed


def phase_witness(graph, types, preimages, centers, q, epsilon):
    multiplicity = [sum(preimages[t][j] for t in bits(epsilon)) % q
                    for j in range(len(centers))]
    words = [[] for _ in graph]
    for x, value in zip(centers, multiplicity):
        if value:
            words[x].append(Gate("X", Fraction(value, q)))
    for z, kind in enumerate(types):
        if kind == 2:
            value = -sum(s for x, s in zip(centers, multiplicity) if graph[z] >> x & 1)
            if value % (2 * q):
                words[z].append(Gate("Z", Fraction(value, q)))
    return LocalUnitary(tuple(tuple(word) for word in words))


def css_affine(graph, types, edges):
    n, h = len(graph), len(edges)
    width = 2 * n + h
    adjacency_bits = [unpack(row, n) for row in graph]
    edge_bits = [[unpack(row, n) for row in edge] for edge in edges]
    equations = []
    for i, j in combinations(range(n), 2):
        rhs = adjacency_bits[i][j]
        row = ((1 << i) | (1 << j)) if rhs else 0
        row ^= (graph[i] & graph[j]) << n
        row ^= pack(edge[i][j] for edge in edge_bits) << (2 * n)
        equations.append(row | (rhs << width))
    if h:
        equations += [1 << (n + z) for z in range(n) if types[z] == 2]
        equations += [(1 << x) | (1 << z) | (1 << width)
                      for x in range(n) if types[x] == 1 for z in bits(graph[x])]
        return solve(equations, width)
    for anchor in (1 << n, graph[0] << n):
        value = solve(equations + [anchor], width)
        if value is not None:
            return value
    return None


def projector_lift(graph, solution):
    n = len(graph)
    mask = (1 << n) - 1
    a, u = solution & mask, (solution >> n) & mask
    b = odd(graph, u)
    words = []
    for v in range(n):
        av, bv, uv = (value >> v & 1 for value in (a, b, u))
        def act(vector):
            x, z = vector & 1, vector >> 1
            return ((av * x) ^ (bv * z)) | (((uv * x) ^ ((1 ^ av) * z)) << 1)
        image = next((p for p in (1, 2, 3) if act(p) == p), None)
        null = next((p for p in (1, 2, 3) if act(p) == 0), None)
        if image is None or null is None:
            raise ArithmeticError("CSS affine solution has an invalid projector")
        words.append(clifford_lift((image & 1, null & 1, image >> 1, null >> 1)))
    return LocalUnitary(tuple(words))


def css_component(original):
    n = len(original)
    if n <= 2:
        final = LocalUnitary(((H,), ()) if n == 2 else ((),))
        return final, final.conjugate_clifford(graph_code(original))
    graph, _, types, initial = geometry(original)
    edges, preimages, centers, q = edge_space(graph, types)
    solution = css_affine(graph, types, edges)
    if solution is None:
        return None
    epsilon = solution >> (2 * n)
    changed = change_graph(graph, edges, epsilon)
    phase = phase_witness(graph, types, preimages, centers, q, epsilon)
    final = projector_lift(changed, solution)
    target = final.conjugate_clifford(graph_code(changed))
    if target.pure_checks() is None:
        raise ArithmeticError("Recovered target is not CSS")
    return initial.then(phase).then(final), target


def pair_affine(source, target, source_types, target_types, edges):
    n, h = len(source), len(edges)
    width = 4 * n + h
    xi = sum((target_types[v] & 1) << v for v in range(n) if source_types[v] == 2)
    zeta = sum((target_types[v] >> 1) << v for v in range(n) if source_types[v] == 2)
    rows = []
    for u in range(n):
        for v in range(n):
            row = (source[u] & target[v]) << n
            row ^= ((source[u] >> v) & 1) << v
            row ^= ((target[u] >> v) & 1) << (3 * n + u)
            row ^= int(u == v) << (2 * n + u)
            for j, edge in enumerate(edges):
                c = ((edge[u] & xi & target[v]).bit_count()
                     + ((edge[u] >> v) & 1) * ((zeta >> v) & 1)) & 1
                row ^= c << (4 * n + j)
            rows.append(row)
    fixed = [v for v, kind in enumerate(source_types) if kind]
    for v in fixed:
        tx, tz = target_types[v] & 1, target_types[v] >> 1
        if source_types[v] == 1:
            rows += [(1 << (3 * n + v)) | (tx << width),
                     (1 << (2 * n + v)) | (tz << width)]
        else:
            rows += [(1 << (n + v)) | (tx << width), (1 << v) | (tz << width)]
    if fixed:
        v = fixed[0]
        tx, tz = target_types[v] & 1, target_types[v] >> 1
        determinant = ((tx << v) | (tz << (n + v)) if source_types[v] == 1
                       else (tz << (3 * n + v)) | (tx << (2 * n + v)))
        alternatives = [rows + [determinant | (1 << width)]]
    else:
        alternatives = [rows + [(1 << (j * n)) | (value << width)
                                for j, value in enumerate(block)]
                        for block in cartesian_product(range(2), repeat=4)
                        if block[0] * block[3] ^ block[1] * block[2]]
    for equations in alternatives:
        solution = solve(equations, width)
        if solution is not None:
            return solution
    return None


def pair_lift(source, target, solution):
    n = len(source)
    words = [clifford_lift(tuple((solution >> (j * n + v)) & 1 for j in (3, 2, 1, 0)))
             for v in range(n)]
    lift = LocalUnitary(tuple(words))
    rows = list(lift.conjugate_clifford(graph_code(source)).generators)
    for v in range(n):
        p = next(j for j in range(v, n) if rows[j].x >> v & 1)
        rows[v], rows[p] = rows[p], rows[v]
        for j in range(n):
            if j != v and rows[j].x >> v & 1:
                rows[j] = rows[j] * rows[v]
    correction = []
    for v, row in enumerate(rows):
        if (row.x, row.z) != (1 << v, target[v]):
            raise ArithmeticError("Recovered Clifford does not map graph stabilizers")
        correction.append((Gate("Z", 1),) if row.sign else ())
    return lift.then(LocalUnitary(tuple(correction)))


def pair_component(original, target):
    n = len(original)
    if n <= 2:
        return LocalUnitary.identity(n)
    graph, cover, types, initial = geometry(original)
    peer = []
    for support, basis in cover:
        yes, other = minimal_test(target, support)
        if not yes or len(basis) != len(other):
            return None
        peer.append((support, other))
    target_types = types_from_cover(peer, n)
    if any((a == 0) != (b == 0) for a, b in zip(types, target_types)):
        return None
    edges, preimages, centers, q = edge_space(graph, types)
    solution = pair_affine(graph, target, types, target_types, edges)
    if solution is None:
        return None
    epsilon = solution >> (4 * n)
    changed = change_graph(graph, edges, epsilon)
    phase = phase_witness(graph, types, preimages, centers, q, epsilon)
    final = pair_lift(changed, target, solution)
    return initial.then(phase).then(final)


def pure_to_css(code):
    graph, initial = graph_conversion(code)
    words, rows = [()] * code.n, []
    for vertices in components(graph):
        result = css_component(induced(graph, vertices))
        if result is None:
            return None
        local, target = result
        for i, v in enumerate(vertices):
            words[v] = local.gates[i]
        for row in target.generators:
            x = sum(((row.x >> i) & 1) << v for i, v in enumerate(vertices))
            z = sum(((row.z >> i) & 1) << v for i, v in enumerate(vertices))
            rows.append(Pauli(x, z, row.phase))
    return initial.then(LocalUnitary(tuple(words))), StabilizerCode(code.n, tuple(rows))


def to_css(code):
    """Return a constructive CSSResult, or None if no local unitary exists.

    The output retains signed checks. It has the same n and k as the input.
    No permutation, ancillary physical qubit, or prescribed logical basis is
    allowed. General codes use the canonical 2n-qubit purification internally.
    """
    if not isinstance(code, StabilizerCode):
        raise TypeError("Expected a StabilizerCode")
    checks = code.pure_checks()
    if checks is not None:
        return CSSResult(LocalUnitary.identity(code.n), StabilizerCode(code.n, checks), checks)
    pure = code if code.k == 0 else canonical_purification(code)
    result = pure_to_css(pure)
    if result is None:
        return None
    unitary, target = result
    if code.k:
        unitary = unitary.restrict(range(code.n))
        target = marginal(target, range(code.n))
    checks = target.pure_checks()
    if checks is None or target.k != code.k:
        raise ArithmeticError("CSS marginal has an invalid rank or check type")
    return CSSResult(unitary, StabilizerCode(target.n, checks), checks)


def lu_equivalence(source, target):
    """Return LUResult mapping source to target, or None for a negative answer."""
    if not isinstance(source, StabilizerCode) or not isinstance(target, StabilizerCode):
        raise TypeError("Expected two StabilizerCode objects")
    if source.n != target.n or source.k != target.k:
        return None
    if source.rank == 0:
        return LUResult(LocalUnitary.identity(source.n))
    first = source if source.k == 0 else canonical_purification(source)
    second = target if target.k == 0 else canonical_purification(target)
    a, initial = graph_conversion(first)
    b, target_initial = graph_conversion(second)
    parts = components(a)
    if parts != components(b):
        return None
    words = [()] * len(a)
    for vertices in parts:
        local = pair_component(induced(a, vertices), induced(b, vertices))
        if local is None:
            return None
        for i, v in enumerate(vertices):
            words[v] = local.gates[i]
    unitary = initial.then(LocalUnitary(tuple(words))).then(target_initial.inverse())
    return LUResult(unitary.restrict(range(source.n)))
