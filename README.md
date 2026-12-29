# LUtoCSS — Local-unitary equivalence and LU-to-CSS conversion

**LUtoCSS** is a Python package for testing local-unitary (LU) equivalence
of stabilizer codes and converting them to Calderbank–Shor–Steane (CSS)
form. Both algorithms run in deterministic polynomial time and construct
the exact single-qubit gates whenever a solution exists.

The algorithms are described in Mingyuan Wang’s
[*Local-unitary equivalence and CSS representatives of stabilizer codes* (arXiv:2612.11944)](https://arxiv.org/abs/2612.11944).

| Problem | Python function | Result on success |
| --- | --- | --- |
| LU equivalence (Theorem II.2) | `lu_equivalence(source, target)` | Gates mapping the source code space onto the specified target |
| LU-to-CSS conversion (Theorem II.3) | `to_css(source)` | A CSS target, its independent signed X and Z checks, and the gates mapping the source onto it |

Both functions return `None` when no solution exists. They accept signed,
possibly redundant stabilizer generators for states and codes with any
`0 <= k <= n`. Qubit labels are fixed. The gates may act nontrivially on
the encoded qubits.

## How does LU-to-CSS conversion differ from LC-to-CSS conversion?

Local Clifford (LC) conversion restricts each single-qubit gate to the
Clifford group. Allowing arbitrary single-qubit unitaries makes more codes
convertible. For example, applying T† to every qubit of the `[[27,1,3]]`
code in Proposition C.1 gives a CSS code. No local Clifford operation can
take that source to any CSS code.

Theorem II.1 shows what happens once we reach CSS form. All CSS codes in
the same LU orbit belong to a single LC class.

The [distance-three examples](#distance-three-examples) below let you run
both algorithms on this code and verify the
[logical gate for the reverse switch](https://mingyuanwang.org/publications/lu-to-css/#example).

## Quick start

Use Python 3.10 or later. The solver uses only the Python standard library.
Run these commands from the repository root.

```sh
python -m pip install .
python -m lu_css to-css examples/triangle.json
```

For this three-qubit graph state, the JSON output reports
`"convertible": true` and gives the CSS checks `+XXI`, `+IXX`, and `+ZZZ`
along with the gates that produce them.

## Python API

```python
from lu_css import StabilizerCode, lu_equivalence, to_css

source = StabilizerCode.from_paulis(["XZ", "ZX"])
target = StabilizerCode.from_paulis(["XX", "ZZ"])

pair = lu_equivalence(source, target)
if pair is not None:
    print(pair.unitary.to_dict())

css = to_css(source)
if css is not None:
    print(css.target.to_paulis())
    print(css.unitary.to_dict())
```

Here a Hadamard on qubit 1 maps `XZ` to `XX` and `ZX` to `ZZ`. The first
call asks for a map to that specific target. The second takes only the
source and finds a CSS target on its own.

The leftmost Pauli letter is qubit 0. An omitted sign means positive.
Invalid stabilizers raise an exception. Apply gates in the order listed,
with exact angles in units of π.
See [API conventions](docs/api.md) for packed inputs, signs, and gate formats.

The command line accepts JSON stabilizers or adjacency matrices. Use
`python -m lu_css equivalent source.json target.json` for pair equivalence.
Output is JSON. Use `--output path.json` to write it to a file. Exit status is
0 for YES, 1 for NO, and 2 for invalid input or an I/O error.

## Distance-three examples

From the repository root, load a source code and a known CSS target.

```python
from examples.seed_codes import seed_code
from lu_css import lu_equivalence, to_css

source, target = seed_code(27)  # Also accepts 30 or 34.
assert to_css(source) is not None
assert lu_equivalence(source, target) is not None
```

These examples have parameters `[[27,1,3]]`, `[[30,2,3]]`, and `[[34,5,3]]`.
All three admit LU-to-CSS conversion and lie outside every LC class
containing a CSS code. Run `python -m examples.seed_codes 27` to print the
source as JSON or add `--target` for its CSS target.

In the reverse direction, a transversal T layer on the first 27 qubits
maps the CSS target back to the source. With the encodings in Section VI,
this switch implements a logical T† on the first logical qubit and leaves
the others unchanged. Run `python -m examples.verify_transversal` to check
the [relative phases](examples/transversal_results.json) on every logical
basis state of all three examples.

## Validation

The test suite uses NumPy for independent checks.

```sh
python -m pip install ".[test]"
python -B tools/validate.py --report outputs/validation.json
```

Expect **22 passing tests**. The [recorded validation report](results/validation.json)
contains the test outcomes and source hashes. The command above writes a
separate report to the ignored `outputs/` directory.

| Validation | Scope | Expected result |
| --- | --- | --- |
| CSS graph decisions | All 1,099 labelled graphs through five vertices | Agreement with the enumerated LC classification and valid witnesses |
| Pair decisions | All 4,165 ordered graph pairs through four vertices | Agreement with LC-orbit labels and valid witnesses |
| Non-Clifford examples | A 27-qubit graph pair and the three seed codes | Positive decisions and exact witnesses for both algorithms |

[Validation details](docs/validation.md) describe the signed-code, modular,
phase, distance, and complete logical-basis checks. The paper proves the
general correctness and complexity results.

## Repository guide

| Path | Contents |
| --- | --- |
| [`lu_css/`](lu_css/__init__.py) | Algorithms and exact stabilizer/gate representations |
| [`examples/`](examples/seed_codes.py) | JSON inputs and seed-code generators |
| [`tests/`](tests/) | Independent finite validation |
| `docs/` | [Algorithms](docs/algorithms.md), [API](docs/api.md), and [reproduction](docs/validation.md) |
| [`results/`](results/validation.json) | Recorded validation results and source hashes |
| [`tools/`](tools/validate.py) | Validation runner |

Both algorithms use minimal stabilizer supports to reduce graph-state
searches to binary affine equations. For `n` physical qubits and `m` supplied
generators in total, the implementation uses `O(m n^2 + n^4 log^3(n+1))`
bit operations. See [algorithm details](docs/algorithms.md).

## License and citation

[MIT License](LICENSE), copyright 2026 Mingyuan Wang.
Please cite the paper when using this implementation.

Mingyuan Wang. *Local-unitary equivalence and CSS representatives of stabilizer codes*.
[arXiv:2612.11944](https://arxiv.org/abs/2612.11944) (2026).

Machine-readable citation metadata is in [CITATION.cff](CITATION.cff).
