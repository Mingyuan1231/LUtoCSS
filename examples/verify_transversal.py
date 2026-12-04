"""Verify the transversal gate on the three logical bases in Sec. VI.

From the repository root, run `python -m examples.verify_transversal`.
The corresponding output is recorded in examples/transversal_results.json.
"""
import json

from examples.seed_codes import seed_code
from tests.exact_oracles import fixes_state, seed_basis


def verify(n):
    output_code, css_code = seed_code(n)
    css_checks = [(g.x, g.z, g.phase) for g in css_code.generators]
    output_checks = [(g.x, g.z, g.phase) for g in output_code.generators]
    active_wires = (1 << 27) - 1
    logical_qubits = css_code.k
    phases_by_b = [set(), set()]
    basis_states = 0
    amplitudes = 0
    for index, output_state in enumerate(seed_basis(n)):
        # seed_basis orders the logical labels (b,c) by b and then by c.
        b = index >> (logical_qubits - 1)
        css_state = dict.fromkeys(output_state, 0)
        if not (fixes_state(css_checks, css_state) and fixes_state(output_checks, output_state)):
            raise AssertionError(f"Invalid logical basis state {index} for n={n}")
        for word, output_phase in output_state.items():
            # Phases are exponents of exp(i*pi/4). Physical T contributes
            # one per occupied active wire to the uniform CSS amplitude.
            physical_phase = (word & active_wires).bit_count()
            phases_by_b[b].add((physical_phase - output_phase) % 8)
        basis_states += 1
        amplitudes += len(output_state)
    if basis_states != 1 << logical_qubits or phases_by_b != [{0}, {7}]:
        raise AssertionError(f"Incorrect logical action for n={n}: {phases_by_b}")
    return dict(n=n, k=logical_qubits, logical_basis_states=basis_states,
                amplitudes_checked=amplitudes,
                phase_exponents_mod_8_by_b=[sorted(group) for group in phases_by_b])


if __name__ == "__main__":
    print(json.dumps([verify(n) for n in (27, 30, 34)], indent=2))
