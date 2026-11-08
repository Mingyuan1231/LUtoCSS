"""The manuscript's [[27,1,3]], [[30,2,3]], and [[34,5,3]] examples.

Run from the repository root: python -m examples.seed_codes 27
Outputs JSON suitable for the command-line interface, without external data.
"""
from itertools import combinations
import argparse
import json

from lu_css import Pauli, StabilizerCode


def seed_code(n=27):
    """Return (non-CSS source, known CSS target); T-dagger^27 maps the codes."""
    if n not in (27, 30, 34):
        raise ValueError("Choose n = 27, 30, or 34")
    p = n - 27
    columns = [sum(1 << i for i in subset) for size in (4, 5)
               for subset in combinations(range(6), size)]
    frows = [sum(((column >> i) & 1) << j for j, column in enumerate(columns))
             for i in range(6)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3)][:p]
    mcols = [(1 << a) | (1 << b) for a, b in edges]
    mrows = [sum(((column >> i) & 1) << j for j, column in enumerate(mcols))
             for i in range(6)]
    parity = [sum(((j + 1) >> r & 1) << j for j in range(p)) for r in range(3)]
    h = [Pauli(0, column | (1 << (6 + j))) for j, column in enumerate(columns)]
    zchecks = [h[j] * h[0] for j in range(1, 15)] + h[15:]
    for row in parity:
        if row:
            low = 0
            for j, column in enumerate(mcols):
                if row >> j & 1:
                    low ^= column
            zchecks.append(Pauli(0, low | (row << 27)))
    xrows = [(1 << i) | (frows[i] << 6) | (mrows[i] << 27) for i in range(6)]
    source = [Pauli(x, 63 ^ (1 << i)) * h[0] for i, x in enumerate(xrows)] + zchecks
    target = [Pauli(x, 0) for x in xrows] + zchecks
    return StabilizerCode(n, tuple(source)), StabilizerCode(n, tuple(target))


def graph_pair():
    """27-qubit graph pair related by a level-two generalized complementation."""
    columns = [sum(1 << i for i in subset) for size in (4, 5)
               for subset in combinations(range(6), size)]
    adjacency = [[0] * 27 for _ in range(27)]
    for j, column in enumerate(columns, 6):
        for i in range(6):
            adjacency[i][j] = adjacency[j][i] = column >> i & 1
    bipartite = StabilizerCode.from_graph(adjacency)
    for i, j in combinations(range(6), 2):
        adjacency[i][j] = adjacency[j][i] = 1
    return StabilizerCode.from_graph(adjacency), bipartite


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=(27, 30, 34), nargs="?", default=27)
    parser.add_argument("--target", action="store_true")
    args = parser.parse_args()
    print(json.dumps(seed_code(args.n)[int(args.target)].to_dict(), indent=2))
