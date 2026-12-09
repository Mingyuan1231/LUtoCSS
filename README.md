# Local-unitary equivalence and CSS conversion

Code for Mingyuan Wang's *Local-unitary equivalence and CSS representatives of stabilizer codes* ([arXiv:2612.11944](https://arxiv.org/abs/2612.11944)).

The package implements two constructive algorithms on fixed labelled qubits:

* `lu_equivalence(source, target)` decides LU equivalence and returns a product
  of single-qubit unitaries mapping the source code to the target.
* `to_css(source)` returns a local unitary and independent signed X/Z checks
  for a CSS representative, or determines that none exists.

Both accept signed, redundant stabilizer generators and any `0 <= k <= n`.
Decisions and witnesses use exact arithmetic. The core uses the standard
library and works independently of a manuscript checkout.

## Quick start

Use Python 3.10 or later. From the repository root:

```sh
python -m pip install ".[test]"
python -m lu_css to-css examples/triangle.json
python -B tools/validate.py --report outputs/validation.json
```

Expected: a positive CSS conversion and **22 passing tests**. NumPy is required
only for the tests; `python -m pip install .` installs the core alone.

The distributed [validation result](results/validation.json) records the test
outcome and source hashes. Reruns write to ignored `outputs/` directories.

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

The leftmost Pauli letter is qubit 0; an omitted sign means positive.
`None` denotes a negative decision. Invalid stabilizers raise an exception.
Returned gate words act first-gate-first, with exact angles in units of pi.
See [API conventions](docs/api.md) for packed inputs, signs, and gate formats.

The command line accepts JSON stabilizers or adjacency matrices. Use
`python -m lu_css equivalent source.json target.json` for pair equivalence.
Output is JSON; `--output path.json` writes it to a file. Exit status is
0 for YES, 1 for NO, and 2 for invalid input or an I/O error.

## Examples and validation

The seed-code generator returns the source and a known CSS target:

```python
from examples.seed_codes import seed_code
from lu_css import lu_equivalence, to_css

source, target = seed_code(27)  # Also accepts 30 or 34.
assert to_css(source) is not None
assert lu_equivalence(source, target) is not None
```

These examples have parameters `[[27,1,3]]`, `[[30,2,3]]`, and `[[34,5,3]]`.
They are LU-to-CSS but not LC-to-CSS. `python -m examples.seed_codes 27`
emits the source as JSON; add `--target` for its CSS target.

Run `python -m examples.verify_transversal` to verify the logical gate on
every basis state of the three encodings. The [recorded phases](examples/transversal_results.json)
give exponents 0 and 7 modulo 8 for logical bit values 0 and 1, respectively.

| Validation | Scope | Expected result |
| --- | --- | --- |
| CSS graph decisions | All 1,099 labelled graphs through five vertices | Agreement with the enumerated LC classification; valid witnesses |
| Pair decisions | All 4,165 ordered graph pairs through four vertices | Agreement with LC-orbit labels; valid witnesses |
| Non-Clifford examples | A 27-qubit graph pair and the three seed codes | Positive decisions and exact witnesses for both algorithms |

[Validation details](docs/validation.md) describe the signed-code, modular,
phase, distance, and complete logical-basis checks. Finite tests support the
implementation; the general correctness and complexity results are proved
in the accompanying manuscript.

## Repository guide

| Path | Contents |
| --- | --- |
| [`lu_css/`](lu_css/__init__.py) | Algorithms and exact stabilizer/gate representations |
| [`examples/`](examples/seed_codes.py) | JSON inputs and seed-code generators |
| [`tests/`](tests/) | Independent finite validation |
| `docs/` | [Algorithms](docs/algorithms.md), [API](docs/api.md), and [reproduction](docs/validation.md) |
| [`results/`](results/validation.json) | Recorded validation results and source hashes |
| [`tools/`](tools/validate.py) | Validation runner |

The algorithms preserve qubit labels and allow arbitrary logical action.
Their graph-stage bit complexity is `O(N^4 log^3(N+1))`; signed input
processing adds `O(m n^2)`. See [algorithm details](docs/algorithms.md).

## License and citation

[MIT License](LICENSE), copyright 2026 Mingyuan Wang.
Please cite the paper when using this implementation.

Mingyuan Wang. *Local-unitary equivalence and CSS representatives of stabilizer codes*.
[arXiv:2612.11944](https://arxiv.org/abs/2612.11944) (2026).

Machine-readable citation metadata is in [CITATION.cff](CITATION.cff).
