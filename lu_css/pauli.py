"""Signed Hermitian Paulis and validated stabilizer code spaces."""
from dataclasses import dataclass
from numbers import Integral

from ._binary import bits, insert, kernel, symplectic


def integer(value, name):
    if not isinstance(value, Integral):
        raise ValueError(f"{name} must be an integer")
    return int(value)


@dataclass(frozen=True)
class Pauli:
    """i**phase X**x Z**z, with packed masks and qubit 0 at bit 0.

The phase is an exponent modulo four, not a Hermitian sign bit.
Use from_word() for signed I/X/Y/Z strings.
"""

    x: int
    z: int
    phase: int = 0

    def __post_init__(self):
        for key in ("x", "z", "phase"):
            object.__setattr__(self, key, integer(getattr(self, key), key))
        if self.x < 0 or self.z < 0:
            raise ValueError("Pauli masks must be nonnegative")
        object.__setattr__(self, "phase", self.phase % 4)

    @classmethod
    def from_word(cls, word):
        """Parse e.g. '-YXI'; the leftmost letter is qubit 0."""
        if not isinstance(word, str):
            raise ValueError("A Pauli word must be a string")
        negative = word.startswith("-")
        body = word[1:] if word.startswith(("+", "-")) else word
        if any(c not in "IXYZ" for c in body):
            raise ValueError("Expected an optional +/- followed by I, X, Y, Z")
        x = sum(1 << i for i, c in enumerate(body) if c in "XY")
        z = sum(1 << i for i, c in enumerate(body) if c in "ZY")
        return cls(x, z, body.count("Y") + 2 * negative)

    @property
    def sign(self):
        value = (self.phase - (self.x & self.z).bit_count()) % 4
        if value & 1:
            raise ValueError("The Pauli operator is not Hermitian")
        return value // 2

    def to_word(self, n):
        if (self.x | self.z) >> n:
            raise ValueError("Pauli exceeds the specified number of qubits")
        return ("-" if self.sign else "+") + "".join(
            "IXZY"[((self.x >> i) & 1) + 2 * ((self.z >> i) & 1)]
            for i in range(n))

    def __mul__(self, other):
        return Pauli(self.x ^ other.x, self.z ^ other.z,
                     self.phase + other.phase + 2 * (self.z & other.x).bit_count())

    def commutes(self, other):
        return ((self.x & other.z).bit_count()
                + (self.z & other.x).bit_count()) % 2 == 0

    def h(self, i):
        x, z = (self.x >> i) & 1, (self.z >> i) & 1
        return Pauli(self.x ^ ((x ^ z) << i), self.z ^ ((x ^ z) << i),
                     self.phase + 2 * x * z)

    def s(self, i):
        x = (self.x >> i) & 1
        return Pauli(self.x, self.z ^ (x << i), self.phase + x)


def product(rows, coefficients):
    value = Pauli(0, 0)
    for i in bits(coefficients):
        value = value * rows[i]
    return value


def independent(rows, n):
    """Signed echelon basis; reject anticommutation or generated -I."""
    pivots = {}
    for row in rows:
        if not isinstance(row, Pauli):
            raise ValueError("Generators must be Pauli objects")
        if (row.x | row.z) >> n:
            raise ValueError("A generator exceeds the code width")
        row.sign  # Validate Hermiticity even for a redundant generator.
        if any(not row.commutes(old) for old in pivots.values()):
            raise ValueError("Stabilizer generators must commute")
        while row.x or row.z:
            p = (row.x | (row.z << n)).bit_length() - 1
            if p not in pivots:
                pivots[p] = row
                break
            row = row * pivots[p]
        else:
            if row.phase:
                raise ValueError("The signed stabilizer group contains -I")
    return tuple(pivots[p] for p in sorted(pivots))


@dataclass(frozen=True)
class StabilizerCode:
    """A code on fixed labelled qubits, including redundant signed input.

Construct with from_paulis(), from_tableau(), or from_graph(). Stored
generators are an independent signed basis; logical bases are unrestricted.
"""

    n: int
    generators: tuple[Pauli, ...]

    def __post_init__(self):
        n = integer(self.n, "n")
        if n < 0:
            raise ValueError("n must be nonnegative")
        object.__setattr__(self, "n", n)
        object.__setattr__(self, "generators", independent(tuple(self.generators), n))

    @classmethod
    def from_paulis(cls, words, *, n=None):
        if isinstance(words, str):
            raise ValueError("Pass an iterable of Pauli words, not a single string")
        words = tuple(words)
        if any(not isinstance(w, str) for w in words):
            raise ValueError("Pauli words must be strings")
        lengths = [len(w) - int(w.startswith(("+", "-"))) for w in words]
        if n is None:
            if not words:
                raise ValueError("Specify n for an empty generating set")
            n = lengths[0]
        n = integer(n, "n")
        if any(length != n for length in lengths):
            raise ValueError("Pauli word lengths must equal n")
        return cls(n, tuple(Pauli.from_word(w) for w in words))

    @classmethod
    def from_tableau(cls, labels, *, n, signs=None):
        """Interleaved packed labels: bit 2*i is x_i, bit 2*i+1 is z_i."""
        n = integer(n, "n")
        if n < 0:
            raise ValueError("n must be nonnegative")
        labels = tuple(labels)
        signs = (0,) * len(labels) if signs is None else tuple(signs)
        if len(labels) != len(signs):
            raise ValueError("One sign bit is required per label")
        rows = []
        for label, sign in zip(labels, signs):
            label, sign = integer(label, "label"), integer(sign, "sign")
            if label < 0 or label >> (2 * n) or sign not in (0, 1):
                raise ValueError("Invalid label width or sign bit")
            x = sum(((label >> (2 * i)) & 1) << i for i in range(n))
            z = sum(((label >> (2 * i + 1)) & 1) << i for i in range(n))
            rows.append(Pauli(x, z, (x & z).bit_count() + 2 * sign))
        return cls(n, tuple(rows))

    @classmethod
    def from_graph(cls, adjacency):
        """A symmetric zero-diagonal binary adjacency matrix (nested rows)."""
        matrix = [list(row) for row in adjacency]
        n = len(matrix)
        if any(len(row) != n for row in matrix):
            raise ValueError("Adjacency must be square")
        if any(integer(v, "adjacency entry") not in (0, 1) for row in matrix for v in row):
            raise ValueError("Adjacency entries must be binary")
        if any(matrix[i][i] or any(matrix[i][j] != matrix[j][i] for j in range(n))
               for i in range(n)):
            raise ValueError("Adjacency must be symmetric with zero diagonal")
        return cls(n, tuple(Pauli(1 << i, sum(int(v) << j for j, v in enumerate(row)))
                            for i, row in enumerate(matrix)))

    @property
    def rank(self):
        return len(self.generators)

    @property
    def k(self):
        return self.n - self.rank

    def to_paulis(self):
        return [row.to_word(self.n) for row in self.generators]

    def to_dict(self):
        return {"n": self.n, "k": self.k, "generators": self.to_paulis()}

    def pure_checks(self):
        """Independent X checks followed by Z checks, or None if not CSS."""
        result = []
        for coordinate in ("z", "x"):
            equations = [sum(((getattr(row, coordinate) >> j) & 1) << i
                             for i, row in enumerate(self.generators)) for j in range(self.n)]
            result.extend(product(self.generators, c) for c in kernel(equations, self.rank))
        return tuple(result) if len(result) == self.rank else None


def logical_labels(code):
    """Symplectic basis of S-perp/S in grouped x|z coordinates."""
    n = code.n
    pivots = {}
    for row in code.generators:
        insert(pivots, row.x | (row.z << n))
    centralizer = kernel([row.z | (row.x << n) for row in code.generators], 2 * n)
    quotient = [row for row in centralizer if insert(pivots, row)]
    result = []
    while quotient:
        first = quotient.pop(0)
        index = next(i for i, row in enumerate(quotient) if symplectic(first, row, n))
        second = quotient.pop(index)
        result.extend((first, second))
        quotient = [row ^ (first if symplectic(row, second, n) else 0)
                    ^ (second if symplectic(row, first, n) else 0) for row in quotient]
    return result


def canonical_purification(code):
    """2n-qubit vec(Pi_C)/sqrt(2**k), physical register first."""
    n, rows = code.n, list(code.generators)
    rows += [Pauli(row.x << n, row.z << n, -row.phase) for row in code.generators]
    mask = (1 << n) - 1
    for label in logical_labels(code):
        x, z = label & mask, label >> n
        rows.append(Pauli(x | (x << n), z | (z << n), 0))
    return StabilizerCode(2 * n, tuple(rows))


def marginal(code, keep):
    """Normalized-projector marginal on the ordered retained qubits."""
    keep = tuple(keep)
    outside = sorted(set(range(code.n)) - set(keep))
    equations = [sum(((getattr(row, coordinate) >> j) & 1) << i
                     for i, row in enumerate(code.generators))
                 for j in outside for coordinate in ("x", "z")]
    rows = []
    for c in kernel(equations, code.rank):
        row = product(code.generators, c)
        x = sum(((row.x >> j) & 1) << i for i, j in enumerate(keep))
        z = sum(((row.z >> j) & 1) << i for i, j in enumerate(keep))
        rows.append(Pauli(x, z, row.phase))
    return StabilizerCode(len(keep), tuple(rows))
