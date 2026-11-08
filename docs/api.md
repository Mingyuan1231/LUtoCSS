# API conventions

## Inputs

`StabilizerCode.from_paulis(words, n=None)` accepts strings such as `"-YXI"`.
The leftmost letter is qubit 0. An omitted sign is positive. Supply `n` for
an empty list, which represents the full Hilbert space. Zero-qubit inputs
are supported.

Generators must be Hermitian and commute. Consistent redundant generators
are accepted; a group containing `-I` is rejected. Stored generators form
an independent signed basis, with `k = n - rank`.

Other constructors are:

| Constructor | Input convention |
| --- | --- |
| `from_graph(adjacency)` | Nested symmetric binary matrix with zero diagonal |
| `from_tableau(labels, n=n, signs=eta)` | Packed integers: bits `2*i`, `2*i+1` are `x_i`, `z_i`; `eta` gives Hermitian sign bits |
| `StabilizerCode(n, generators)` | Iterable of `Pauli` objects |

`Pauli(x, z, phase)` means `i**phase X**x Z**z`, with separate bit masks.
Thus `Pauli(1, 1, 1)` is `+Y` and `Pauli(1, 1, 3)` is `-Y`. Computational
basis indices put qubit 0 at the least significant bit.

## Results

`lu_equivalence(source, target)` returns `LUResult(unitary)` or `None`.
A successful witness satisfies `U Pi_source U.dagger = Pi_target`.
Different widths or code dimensions give `None`.

`to_css(source)` returns `CSSResult(unitary, target, checks)` or `None`.
The target has the same `n` and `k`, and its generators are independent
signed pure-X / pure-Z checks. `x_checks` and `z_checks` separate the types.
For an input already in CSS form, the witness is the identity.

Qubit labels are fixed and the logical action is unrestricted. Signs on
output checks are retained. Codes and results provide `to_dict()` for
JSON-compatible serialization.

## Exact local gates

`LocalUnitary.gates[i]` is the word on qubit `i`, in application order:
**the first listed gate acts first**. Scalar global phases are immaterial.

| Gate | Matrix |
| --- | --- |
| `Gate("H")` | Hadamard |
| `Gate("Z", t)` | `diag(1, exp(i*pi*t))` |
| `Gate("X", t)` | `H diag(1, exp(i*pi*t)) H` |

Angles are integers or `Fraction` values with power-of-two denominators,
reduced modulo 2. Floating-point angles are rejected. JSON stores the
numerator and denominator of `t`. For example,
`Gate("Z", Fraction(-1, 4))` is T-dagger and serializes as `7/4`.

`first.then(second)` has matrix `second * first`; `inverse()` reverses
order and angles. `conjugate_clifford(code)` performs exact signed tableau
conjugation when every gate is Clifford. `matrices()` returns numerical
2-by-2 matrices for inspection. To form the full matrix with qubit 0 least
significant, take the Kronecker product in reversed qubit order.

## JSON and command line

Input is one of:

```json
{"n": 2, "generators": ["XX", "ZZ"]}
```

```json
{"adjacency": [[0, 1], [1, 0]]}
```

A stabilizer input may include `k`, which is checked against its rank.
The commands are `python -m lu_css to-css source.json` and
`python -m lu_css equivalent source.json target.json`.
Installation also provides the `lu-css` executable.

Positive output contains the unitary and, for conversion, the target code
and X/Z checks. Negative output is `{"equivalent": false}` or
`{"convertible": false}`. `--output path.json` selects an output file.
Exit codes are 0 for YES, 1 for NO, and 2 for invalid input or I/O failure.
