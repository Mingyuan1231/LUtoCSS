# Validation and reproduction

From the repository root:

```sh
python -m pip install ".[test]"
python -B tools/validate.py --report outputs/validation.json
```

Expected: `tests_run: 22`, `failures: 0`, `errors: 0`, `skipped: 0`, and
`all_checks_passed: true`. The distributed result is
[`results/validation.json`](../results/validation.json). Reports include the
Python version, elapsed time, and SHA-256 hashes of the tested sources.
The standard library runs the algorithms; NumPy is used only by test oracles.

## Checks and expected results

| Check | Finite scope | Expected result |
| --- | --- | --- |
| Binary and modular elimination | 280 binary systems; 300 modular systems | Agreement with complete solution/kernel enumeration |
| Incidence constraints | 100 seeded cases; 32 complete edge-image cases; quartic constraints | Agreement with literal constraints and valid modular preimages |
| CSS graph decisions | All 1,099 labelled graphs on 1–5 vertices | Agreement with LC-orbit enumeration and valid signed witnesses |
| Pair decisions | All 4,165 ordered graph pairs through 4 vertices; representative tests through 5 | Agreement with LC-orbit labels and valid signed witnesses |
| Signed arbitrary-k codes | 60 random codes and 60 known CSS-orbit inputs through 5 qubits | Correct full density-matrix transformations |
| Pauli and Clifford arithmetic | 4,096 Pauli products; six signed lifts; 576 Clifford compositions | Correct phases, composition order, and inverses |
| Purification and input handling | Vectorized projectors, Y conjugation, basis changes, redundant rows, and boundary inputs | Correct marginals, signs, and input rejection |
| Non-Clifford examples | One 27-qubit graph pair and the `[[27,1,3]]`, `[[30,2,3]]`, `[[34,5,3]]` seeds | Positive decisions and exact witnesses for both algorithms |

Randomized checks use fixed seeds stored in the test sources. The suite
also tests componentwise anchors using a six-vertex wheel and an isolated
vertex, and checks CLI output and exit codes.

## Seed-code verification

The graph-phase checks enumerate 311,424 assignments across the two
algorithms and compare integer phases modulo `2q`. This covers the full
compressed support of the non-Clifford steps, including purifications on
up to 68 qubits.

A separate verifier evaluates the exported local gate words with exact
2-by-2 matrices over `Q(zeta_8)`. It applies them to all 2, 4, and 32 logical
basis states of the three seed codes and verifies every target check on
every transformed state. Each input basis state has 64 nonzero amplitudes.
The gate evaluation uses no production graph or witness-recovery routine.

For each source and known CSS target, all weight-one and weight-two Paulis
fail to commute with some stabilizer, while an independent weight-three
logical Pauli commutes with all checks. This verifies distance three.
Inconsistent affine necessary conditions certify that the source codes
are not LC-to-CSS.

## Scope

Pauli, modular, graph-phase, and seed checks use exact arithmetic. Small
full-matrix comparisons use absolute tolerance `2e-12` or tighter. These
are finite implementation checks; the manuscript gives the general
correctness and complexity proofs. Recorded elapsed time describes one
test run and is not an asymptotic benchmark.
