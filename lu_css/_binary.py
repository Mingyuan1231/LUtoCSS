"""Exact GF(2) elimination using arbitrary-length packed integer rows.

Bit j is coordinate j. Affine rows store the right-hand side at bit width.
These routines have polynomial bit cost; no space or orbit is enumerated.
"""


def bits(value):
    """Set-bit indices in linear scanning cost, including very wide rows.

    Repeatedly clearing bits of one immutable Python integer would copy the
    whole row for each set bit. Byte chunks keep that cost linear instead.
    """
    for offset, byte in enumerate(value.to_bytes((value.bit_length() + 7) // 8, "little")):
        while byte:
            bit = byte & -byte
            yield 8 * offset + bit.bit_length() - 1
            byte ^= bit


def unpack(value, width):
    """Scalar bits without repeatedly shifting an entire packed row."""
    data = value.to_bytes((width + 7) // 8, "little")
    return [(data[j // 8] >> (j % 8)) & 1 for j in range(width)]


def pack(values):
    """Pack scalar bits in linear cost using mutable bytes."""
    data = bytearray()
    for j, value in enumerate(values):
        if j % 8 == 0:
            data.append(0)
        data[j // 8] |= value << (j % 8)
    return int.from_bytes(data, "little")


def insert(pivots, row):
    """Insert into an echelon basis; return whether the rank increased."""
    while row:
        p = row.bit_length() - 1
        if p not in pivots:
            pivots[p] = row
            return True
        row ^= pivots[p]
    return False


def basis(rows):
    pivots = {}
    for row in rows:
        insert(pivots, row)
    return [pivots[p] for p in sorted(pivots)]


def kernel(rows, width):
    pivots = {row.bit_length() - 1: row for row in basis(rows)}
    result = []
    for free in range(width):
        if free in pivots:
            continue
        value = 1 << free
        for p in sorted(pivots):
            if (pivots[p] & value).bit_count() & 1:
                value ^= 1 << p
        result.append(value)
    return result


def solve(rows, width):
    """A particular affine solution, or None when inconsistent."""
    mask = (1 << width) - 1
    pivots = {}
    for row in rows:
        while row & mask:
            p = (row & mask).bit_length() - 1
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
        else:
            if row >> width:
                return None
    value = 0
    for p in sorted(pivots):
        if ((pivots[p] >> width) ^ (pivots[p] & value).bit_count()) & 1:
            value |= 1 << p
    return value


def combine(rows, coefficients):
    value = 0
    for j in bits(coefficients):
        value ^= rows[j]
    return value


def symplectic(first, second, n):
    mask = (1 << n) - 1
    return (((first & mask) & (second >> n)).bit_count()
            + ((first >> n) & (second & mask)).bit_count()) & 1
