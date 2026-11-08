"""Exact local gates, stored in application order (first gate acts first).

Z(t*pi) = diag(1, exp(i*t*pi)); X(t*pi) = H Z(t*pi) H.
Only matrix() uses floating-point arithmetic; decisions and stored witnesses
use integers and Fractions throughout. Scalar global phases are immaterial.
"""
import cmath
from dataclasses import dataclass
from fractions import Fraction
from math import pi, sqrt

from .pauli import Pauli


@dataclass(frozen=True)
class Gate:
    kind: str
    angle: Fraction = Fraction(0)

    def __post_init__(self):
        if self.kind not in ("H", "X", "Z"):
            raise ValueError("Gate kind must be H, X, or Z")
        if not isinstance(self.angle, (int, Fraction)):
            raise ValueError("An angle must be an exact integer or Fraction in units of pi")
        angle = Fraction(self.angle) % 2
        if angle.denominator & (angle.denominator - 1):
            raise ValueError("Angles must have a power-of-two denominator")
        if self.kind == "H" and angle:
            raise ValueError("H has no angle parameter")
        object.__setattr__(self, "angle", angle)

    @property
    def is_clifford(self):
        return self.kind == "H" or self.angle.denominator <= 2

    def inverse(self):
        return self if self.kind == "H" else Gate(self.kind, -self.angle)

    def to_dict(self):
        if self.kind == "H":
            return {"gate": "H"}
        return {"gate": self.kind, "numerator": self.angle.numerator,
                "denominator": self.angle.denominator}

    def matrix(self):
        if self.kind == "H":
            s = 1 / sqrt(2)
            return ((s, s), (s, -s))
        phase = cmath.exp(1j * pi * float(self.angle))
        if self.kind == "Z":
            return ((1, 0), (0, phase))
        return (((1 + phase) / 2, (1 - phase) / 2),
                ((1 - phase) / 2, (1 + phase) / 2))


H = Gate("H")
S = Gate("Z", Fraction(1, 2))


def elementary(gate):
    """An H/S word in time order for a Clifford gate."""
    if not gate.is_clifford:
        raise ValueError("Non-Clifford rotations cannot conjugate a Pauli tableau")
    if gate.kind == "H":
        return ("H",)
    word = ("S",) * int(2 * gate.angle)
    return ("H",) + word + ("H",) if gate.kind == "X" else word


def conjugate(row, gate, qubit):
    for name in elementary(gate):
        row = row.h(qubit) if name == "H" else row.s(qubit)
    return row


def _clifford_table():
    identity = (Pauli(1, 0), Pauli(0, 1))
    table = {identity: ()}
    queue = [identity]
    for signature in queue:
        for gate in (H, S):
            new = tuple(conjugate(row, gate, 0) for row in signature)
            if new not in table:
                table[new] = table[signature] + (gate,)
                queue.append(new)
    return table


_CLIFFORDS = _clifford_table()
_LIFTS = {}
for _word in ((), (H,), (S,), (S, H), (H, S), (H, S, H)):
    _images = [Pauli(1, 0), Pauli(0, 1)]
    for _gate in _word:
        _images = [conjugate(row, _gate, 0) for row in _images]
    _LIFTS[(_images[0].x, _images[0].z, _images[1].x, _images[1].z)] = _word


def clifford_lift(block):
    """Lift row-action block (a,b,c,d): (x,z) -> (xa+zc, xb+zd)."""
    return _LIFTS[tuple(block)]


def compact(word):
    result = []
    identity = (Pauli(1, 0), Pauli(0, 1))
    signature = identity
    for gate in word:
        if not isinstance(gate, Gate):
            raise ValueError("Local gates must be Gate objects")
        if gate.is_clifford:
            signature = tuple(conjugate(row, gate, 0) for row in signature)
        else:
            result.extend(_CLIFFORDS[signature])
            signature = identity
            result.append(gate)
    result.extend(_CLIFFORDS[signature])
    return tuple(result)


def _matmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2))
                 for i in range(2))


@dataclass(frozen=True)
class LocalUnitary:
    """One exact time-ordered gate word per qubit, modulo global phase."""

    gates: tuple[tuple[Gate, ...], ...]

    def __post_init__(self):
        object.__setattr__(self, "gates", tuple(compact(word) for word in self.gates))

    @classmethod
    def identity(cls, n):
        return cls(((),) * n)

    def then(self, other):
        """Apply self first, then other: the physical product is other*self."""
        if len(self.gates) != len(other.gates):
            raise ValueError("Local unitaries must have the same number of qubits")
        return LocalUnitary(tuple(a + b for a, b in zip(self.gates, other.gates)))

    def inverse(self):
        return LocalUnitary(tuple(tuple(g.inverse() for g in reversed(word))
                                  for word in self.gates))

    def restrict(self, qubits):
        return LocalUnitary(tuple(self.gates[i] for i in qubits))

    def to_dict(self):
        return {"order": "first gate acts first", "angle_unit": "pi",
                "qubits": [[gate.to_dict() for gate in word] for word in self.gates]}

    def matrices(self):
        """Numerical 2x2 matrices for inspection or small independent tests."""
        matrices = []
        for word in self.gates:
            value = ((1, 0), (0, 1))
            for gate in word:
                value = _matmul(gate.matrix(), value)
            matrices.append(value)
        return matrices

    def conjugate_clifford(self, code):
        """Exact tableau conjugation, requiring every gate to be Clifford."""
        from .pauli import StabilizerCode
        if len(self.gates) != code.n:
            raise ValueError("Unitary and code widths differ")
        rows = list(code.generators)
        for qubit, word in enumerate(self.gates):
            for gate in word:
                rows = [conjugate(row, gate, qubit) for row in rows]
        return StabilizerCode(code.n, tuple(rows))
