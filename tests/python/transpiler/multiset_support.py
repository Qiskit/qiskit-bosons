# This code is a Qiskit project.
#
# (C) Copyright IBM 2026.
#
# This code is licensed under the Apache License, Version 2.0. You may
# obtain a copy of this license in the LICENSE.txt file in the root directory
# of this source tree or at https://www.apache.org/licenses/LICENSE-2.0.
#
# Any modifications or derivative works of this code must retain this
# copyright notice, and modified files need to carry a notice indicating
# that they have been altered from the originals.

"""Testing utilities for the reversible multiset circuits."""

from __future__ import annotations

from collections.abc import Sequence

from qiskit.circuit import ControlledGate, QuantumCircuit


def simulate_basis(qc: QuantumCircuit, state: int) -> int:
    """Applies a circuit of ``X`` and multi-controlled ``X`` gates to one basis state.

    Dense state vectors stop working at a few qubits more than these circuits need, while a
    permutation circuit maps a basis state to a basis state, so it is simulated one bitstring at a
    time. Any other gate raises.
    """
    for instruction in qc.data:
        operation = instruction.operation
        qubits = [qc.find_bit(qubit).index for qubit in instruction.qubits]
        if operation.name == "barrier":
            continue
        if operation.name == "x":
            state ^= 1 << qubits[0]
            continue
        if isinstance(operation, ControlledGate) and operation.base_gate.name == "x":
            controls, target = qubits[:-1], qubits[-1]
            ctrl_state = operation.ctrl_state
            if all(
                ((state >> qubit) & 1) == ((ctrl_state >> position) & 1)
                for position, qubit in enumerate(controls)
            ):
                state ^= 1 << target
            continue
        raise ValueError(f"not a permutation gate: {operation.name}")
    return state


def pack(registers: Sequence[Sequence[int]], values: Sequence[int]) -> int:
    """The basis state that holds ``values`` in ``registers``, every other qubit zero."""
    state = 0
    for register, value in zip(registers, values, strict=True):
        for position, qubit in enumerate(register):
            state |= ((value >> position) & 1) << qubit
    return state


def unpack(registers: Sequence[Sequence[int]], state: int) -> list[int]:
    """The values that ``registers`` hold in a basis state."""
    return [
        sum(((state >> qubit) & 1) << position for position, qubit in enumerate(register))
        for register in registers
    ]
