"""Independent Q(zeta_8) matrices and sparse codeword checks for seed witnesses."""
from fractions import Fraction
from itertools import combinations


ZERO = (Fraction(0),) * 4
ONE = (Fraction(1),) + ZERO[1:]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(a, value):
    return tuple(value * x for x in a)


def multiply(a, b):
    out = [Fraction(0)] * 4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i + j) % 4] += (-1 if i + j >= 4 else 1) * x * y
    return tuple(out)


def root(power):
    power %= 8
    out = [Fraction(0)] * 4
    out[power % 4] = Fraction(-1 if power >= 4 else 1)
    return tuple(out)


ROOTS = [root(i) for i in range(8)]


def matrix_product(a, b):
    return tuple(tuple(add(multiply(a[i][0], b[0][j]), multiply(a[i][1], b[1][j]))
                       for j in range(2)) for i in range(2))


def gate_matrix(gate):
    if gate.kind == "H":
        s = (Fraction(0), Fraction(1, 2), Fraction(0), Fraction(-1, 2))
        return ((s, s), (s, scale(s, -1)))
    power = gate.angle * 4
    if power.denominator != 1:
        raise ValueError("This seed oracle uses eighth roots of unity")
    phase = root(int(power))
    if gate.kind == "Z":
        return ((ONE, ZERO), (ZERO, phase))
    plus = scale(add(ONE, phase), Fraction(1, 2))
    minus = scale(add(ONE, scale(phase, -1)), Fraction(1, 2))
    return ((plus, minus), (minus, plus))


def monomial_action(words, *, post_h=False):
    """Reduce the actual exported gate words using exact 2x2 matrix products.

    The seed pair witnesses are monomial. CSS outputs become monomial after
    applying H on every output qubit, keeping their codeword supports small.
    No production Clifford/tableau routine is used to evaluate these gates.
    """
    result = []
    for word in words:
        matrix = ((ONE, ZERO), (ZERO, ONE))
        for gate in word:
            matrix = matrix_product(gate_matrix(gate), matrix)
        if post_h:
            s = (Fraction(0), Fraction(1, 2), Fraction(0), Fraction(-1, 2))
            matrix = matrix_product(((s, s), (s, scale(s, -1))), matrix)
        columns = []
        for col in range(2):
            nonzero = [(row, ROOTS.index(matrix[row][col])) for row in range(2)
                       if matrix[row][col] != ZERO]
            if len(nonzero) != 1:
                raise ValueError("Expected a monomial seed witness after the output basis change")
            columns.append(nonzero[0])
        if columns[0][0] == columns[1][0]:
            raise ValueError("A monomial unitary must permute the basis")
        result.append(columns)
    return result


def apply_monomial(action, state):
    output = {}
    for label, phase in state.items():
        changed = 0
        for i, columns in enumerate(action):
            bit, increment = columns[label >> i & 1]
            changed |= bit << i
            phase += increment
        output[changed] = phase % 8
    return output


def fixes_state(rows, state):
    """Exact signed Pauli action on unnormalized equal-magnitude amplitudes."""
    for x, z, phase in rows:
        for label, amplitude in state.items():
            actual = (amplitude + 2 * phase + 4 * ((z & label).bit_count() & 1)) % 8
            if state.get(label ^ x) != actual:
                return False
    return True


def seed_basis(n):
    """Explicit orthogonal logical basis from the manuscript's seed formulas."""
    p = n - 27
    columns = [sum(1 << i for i in subset) for size in (4, 5)
               for subset in combinations(range(6), size)]
    frows = [sum(((column >> i) & 1) << j for j, column in enumerate(columns))
             for i in range(6)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3)][:p]
    mrows = [sum(int(i in edge) << j for j, edge in enumerate(edges)) for i in range(6)]
    parity = [sum(((j + 1) >> r & 1) << j for j in range(p)) for r in range(3)]
    extensions = [e for e in range(1 << p) if all((e & h).bit_count() % 2 == 0 for h in parity)]
    for b in (0, 1):
        for e in extensions:
            state = {}
            for a in range(64):
                old, new = b * ((1 << 15) - 1), e
                for i in range(6):
                    if a >> i & 1:
                        old ^= frows[i]
                        new ^= mrows[i]
                label = a | (old << 6) | (new << 27)
                weight = a.bit_count()
                state[label] = 4 * (weight * (weight - 1) // 2 + b * weight) % 8
            yield state
