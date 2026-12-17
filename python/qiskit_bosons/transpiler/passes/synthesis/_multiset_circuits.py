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

"""Reversible circuit primitives on the slots of a multiset encoding.

This module is private: its functions are the building blocks of the native multiset synthesis
plugins and may change without notice. :func:`resolve_register` and :func:`slot_registers` are the
bookkeeping that the plugins share.

All functions append gates to a :class:`~qiskit.circuit.QuantumCircuit` whose qubits are addressed
by integer indices. A *register* is a list of such indices, little-endian: ``register[0]`` holds
bit 0 of the value. A *slot* is the register of one slot of the encoding.

The permutation primitives (comparisons, counters, insertion) are built from ``X`` and multi-
controlled ``X`` gates only, with open controls given by a ``ctrl_state``, so that they map basis
states to basis states and can be checked one bitstring at a time. Every primitive that uses a
helper qubit returns it to zero.

The rotation primitives load an angle that is an arbitrary function of a register's value by its
Walsh series, without arithmetic: the function is expanded in the parities :math:`Z_S` of the
subsets :math:`S` of the register's qubits, and every term of the expansion is one rotation between
two ladders of ``CX`` gates. All terms commute, so the expansion is exact.
"""

from __future__ import annotations

import contextlib
import itertools
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from qiskit.circuit import QuantumCircuit

from ..utils import map_node_single_register

if TYPE_CHECKING:
    from qiskit.circuit import QuantumRegister
    from qiskit.dagcircuit import DAGOpNode

    from qiskit_bosons.mappers import MultisetSpec

    from ... import B2QLayout

Register = Sequence[int]
"""Qubit indices of a register, bit 0 first."""

Control = tuple[int, int]
"""A control qubit and the value (0 or 1) it must hold."""

#: Walsh coefficients below this magnitude are dropped.
WALSH_TOLERANCE = 1e-12


def resolve_register(
    spec: MultisetSpec, in_node: DAGOpNode, b2q_layout: B2QLayout
) -> tuple[MultisetSpec, list[int], QuantumRegister]:
    """Resolves ``spec`` for the register that ``in_node`` acts on, as the plugins need it.

    Returns the spec resolved to the register's number of modes, the register indices of the
    node's modes, and the qubit register, after checking that it holds the slots.
    """
    breg_indices, qreg = map_node_single_register(in_node, b2q_layout)
    num_modes = next(len(breg) for breg in b2q_layout if in_node.qargs[0] in breg)
    resolved = spec.resolve(num_modes)
    if len(qreg) < resolved.total_width:
        raise ValueError(
            f"the qubit register has {len(qreg)} qubits, but the MultisetSpec needs "
            f"{resolved.total_width}. The layout must be derived from the same spec."
        )
    return resolved, breg_indices, qreg


def slot_registers(num_slots: int, width: int) -> list[list[int]]:
    """The registers of ``num_slots`` slots of ``width`` qubits each, slot ``k`` on ``k * width`` on."""
    return [list(range(k * width, (k + 1) * width)) for k in range(num_slots)]


def need_ancillas(ancillas: Sequence[int], needed: int, what: str) -> None:
    """Raises a :class:`ValueError` if there are fewer than ``needed`` ``ancillas`` for ``what``."""
    if len(ancillas) < needed:
        raise ValueError(
            f"{what} needs {needed} ancillas, but the register has {len(ancillas)}. Reserve them "
            "with the num_ancillas argument of MultisetB2QLayout or of the preset."
        )


def bits(value: int, width: int) -> list[int]:
    """The ``width`` lowest bits of ``value``, bit 0 first."""
    return [(value >> position) & 1 for position in range(width)]


def register_controls(register: Register, value: int) -> list[Control]:
    """The controls that select ``value`` on ``register``."""
    return list(zip(register, bits(value, len(register)), strict=True))


def joint_controls(registers: Sequence[Register], values: Sequence[int]) -> list[Control]:
    """The controls that select one value on each of ``registers``."""
    return [
        control
        for register, value in zip(registers, values, strict=True)
        for control in register_controls(register, value)
    ]


def mcx(qc: QuantumCircuit, controls: Sequence[Control], target: int) -> None:
    """Flips ``target`` if every control qubit holds its value.

    Without any control, this is a plain ``X`` gate.
    """
    if not controls:
        qc.x(target)
        return
    qubits = [qubit for qubit, _ in controls]
    state = sum(value << position for position, (_, value) in enumerate(controls))
    qc.mcx(qubits, target, ctrl_state=state)


def load_value(
    qc: QuantumCircuit, register: Register, value: int, controls: Sequence[Control] = ()
) -> None:
    """Adds the constant ``value`` to ``register`` bitwise (XOR), if the ``controls`` hold.

    Started from zero, ``register`` then holds ``value``; applied again, it returns to zero.
    """
    for qubit, bit in zip(register, bits(value, len(register)), strict=True):
        if bit:
            mcx(qc, controls, qubit)


def flip_if_equal(
    qc: QuantumCircuit,
    register: Register,
    value: int,
    target: int,
    controls: Sequence[Control] = (),
) -> None:
    """Flips ``target`` if ``register`` holds ``value`` (and the ``controls`` hold)."""
    mcx(qc, [*controls, *register_controls(register, value)], target)


def flip_if_greater(
    qc: QuantumCircuit,
    register: Register,
    value: int,
    target: int,
    controls: Sequence[Control] = (),
) -> None:
    """Flips ``target`` if the label in ``register`` sorts after ``value``.

    The label 0 marks an empty slot, which sorts after every mode label, so this flips ``target``
    if ``register`` holds 0 or a label greater than ``value``. The constant ``value`` must be a mode
    label, so at least 1.

    The terms are disjoint: a label greater than ``value`` first differs from it at a bit where
    ``value`` has a 0, so there is one multi-controlled ``X`` per such bit, plus one for the empty
    label.
    """
    if value < 1:
        raise ValueError("the constant must be a mode label, at least 1")
    width = len(register)
    if value >= 1 << width:
        raise ValueError(f"the label {value} does not fit into {width} qubits")
    value_bits = bits(value, width)
    for position in range(width):
        if value_bits[position]:
            continue
        higher = [(register[k], value_bits[k]) for k in range(position + 1, width)]
        mcx(qc, [*controls, (register[position], 1), *higher], target)
    # the empty label
    flip_if_equal(qc, register, 0, target, controls)


def add_one(qc: QuantumCircuit, register: Register, controls: Sequence[Control] = ()) -> None:
    """Adds one to ``register``, modulo its size, if the ``controls`` hold."""
    for position in reversed(range(len(register))):
        lower = [(qubit, 1) for qubit in register[:position]]
        mcx(qc, [*controls, *lower], register[position])


def subtract_one(qc: QuantumCircuit, register: Register, controls: Sequence[Control] = ()) -> None:
    """Subtracts one from ``register``, modulo its size, if the ``controls`` hold."""
    for position in reversed(range(len(register))):
        lower = [(qubit, 0) for qubit in register[:position]]
        mcx(qc, [*controls, *lower], register[position])


def count_label(
    qc: QuantumCircuit,
    slots: Sequence[Register],
    label: int,
    counter: Register,
    controls: Sequence[Control] = (),
) -> None:
    """Adds to ``counter`` the number of ``slots`` that hold ``label``.

    Started from zero, ``counter`` then holds the occupation of the mode with that label, or the
    number of empty slots for the label 0. It needs ``bit_length(len(slots))`` qubits to hold every
    count. :func:`uncount_label` undoes it.
    """
    for slot in slots:
        add_one(qc, counter, [*controls, *register_controls(slot, label)])


def uncount_label(
    qc: QuantumCircuit,
    slots: Sequence[Register],
    label: int,
    counter: Register,
    controls: Sequence[Control] = (),
) -> None:
    """Undoes :func:`count_label`."""
    for slot in reversed(slots):
        subtract_one(qc, counter, [*controls, *register_controls(slot, label)])


def controlled_swap(
    qc: QuantumCircuit, first: int, second: int, controls: Sequence[Control]
) -> None:
    """Swaps two qubits if the ``controls`` hold, with two ``CX`` and one multi-controlled ``X``."""
    qc.cx(second, first)
    mcx(qc, [*controls, (first, 1)], second)
    qc.cx(second, first)


def insert_label(
    qc: QuantumCircuit,
    slots: Sequence[Register],
    label: int,
    flag: int,
    controls: Sequence[Control] = (),
) -> None:
    r"""Inserts ``label`` into sorted ``slots`` whose last slot is empty, keeping them sorted.

    The slots hold labels in ascending order with the empty slots last. The label is written into
    the last slot and moved towards the front, past every label that sorts after it, by one
    conditional swap of neighboring slots per step. The condition of step ``k`` (slot ``k - 1``
    sorts after ``label``) is computed into ``flag``, and after the swap it equals "slot ``k``
    sorts after ``label``", which uncomputes it. So ``flag`` returns to zero, and the insertion is
    a permutation of the basis states.

    The insertion of equal labels is stable and the result is the sorted multiset, so on sorted
    inputs with an empty last slot this is the map :math:`m \mapsto m + e_\text{label}`. Its
    inverse, :func:`remove_label`, removes one copy of ``label`` from a sorted state that holds
    it.
    """
    last = len(slots) - 1
    load_value(qc, slots[last], label, controls)
    for k in range(last, 0, -1):
        flip_if_greater(qc, slots[k - 1], label, flag, controls)
        for first, second in zip(slots[k - 1], slots[k], strict=True):
            controlled_swap(qc, first, second, [*controls, (flag, 1)])
        flip_if_greater(qc, slots[k], label, flag, controls)


@dataclass(frozen=True)
class TwoLevelFrame:
    """Two labels of a slot, mapped onto values that differ in one qubit only (the *pivot*)."""

    pivot: int
    """The qubit in which the two labels differ."""
    rest: list[int]
    """The other qubits of the slot."""
    rest_value: int
    """The value that ``rest`` holds on both labels."""
    sign: int
    """``+1`` if the source label has the pivot at zero, ``-1`` if it has it at one."""


@contextlib.contextmanager
def two_level_frame(
    qc: QuantumCircuit, slot: Register, source: int, target: int
) -> Iterator[TwoLevelFrame]:
    """Maps the labels ``source`` and ``target`` of ``slot`` onto values that differ in one qubit.

    The pivot is the lowest bit in which the labels differ. ``CX`` gates from it onto the other
    bits in which they differ leave both labels with the same value on the rest of the slot, and
    are undone when the block ends. Within the block, a rotation of the pivot that is controlled on
    the rest holding :attr:`~TwoLevelFrame.rest_value` is a two-level rotation between the labels.
    """
    difference = source ^ target
    if not difference:
        raise ValueError("the two labels must differ")
    width = len(slot)
    pivot = (difference & -difference).bit_length() - 1
    others = [b for b in range(width) if (difference >> b) & 1 and b != pivot]
    source_bit = (source >> pivot) & 1
    pattern = source ^ (sum(1 << b for b in others) if source_bit else 0)
    rest = [b for b in range(width) if b != pivot]
    rest_value = sum(((pattern >> b) & 1) << position for position, b in enumerate(rest))
    for b in others:
        qc.cx(slot[pivot], slot[b])
    yield TwoLevelFrame(
        pivot=slot[pivot],
        rest=[slot[b] for b in rest],
        rest_value=rest_value,
        sign=1 if source_bit == 0 else -1,
    )
    for b in reversed(others):
        qc.cx(slot[pivot], slot[b])


def remove_label(
    qc: QuantumCircuit,
    slots: Sequence[Register],
    label: int,
    flag: int,
    controls: Sequence[Control] = (),
) -> None:
    """Removes one copy of ``label`` from sorted ``slots`` that hold it; undoes :func:`insert_label`.

    The result is sorted, with its last slot empty.
    """
    fragment = QuantumCircuit(qc.num_qubits)
    insert_label(fragment, slots, label, flag, controls)
    qc.compose(fragment.inverse(), inplace=True)


def flip_if(
    qc: QuantumCircuit,
    registers: Sequence[Register],
    predicate: Callable[[tuple[int, ...]], bool],
    target: int,
    domain: Iterable[tuple[int, ...]] | None = None,
    controls: Sequence[Control] = (),
) -> None:
    """Flips ``target`` if ``predicate`` holds for the values of ``registers``.

    This is a lookup: one multi-controlled ``X`` per tuple of values for which ``predicate`` holds.
    If ``domain`` is given, only its tuples are considered, and ``target`` is left alone for every
    other tuple, as if ``predicate`` were false there.
    """
    if domain is None:
        domain = itertools.product(*(range(1 << len(register)) for register in registers))
    for values in domain:
        if predicate(tuple(values)):
            mcx(qc, [*controls, *joint_controls(registers, values)], target)


def walsh_coefficients(values: np.ndarray) -> np.ndarray:
    r"""The Walsh series of a function on :math:`n` bits, given by its :math:`2^n` values.

    Returns :math:`a_S = 2^{-n} \sum_x f(x) (-1)^{S \cdot x}`, indexed by the bitmask :math:`S`, so
    that :math:`f(x) = \sum_S a_S (-1)^{S \cdot x}`.
    """
    coefficients = np.array(values, dtype=float)
    size = len(coefficients)
    if size & (size - 1):
        raise ValueError("the number of values must be a power of two")
    step = 1
    while step < size:
        for start in range(0, size, 2 * step):
            low = coefficients[start : start + step].copy()
            high = coefficients[start + step : start + 2 * step]
            coefficients[start : start + step] = low + high
            coefficients[start + step : start + 2 * step] = low - high
        step *= 2
    return coefficients / size


def tabulate(
    registers: Sequence[Register], function: Callable[[tuple[int, ...]], float]
) -> np.ndarray:
    """The values of ``function`` over all values of ``registers``, indexed by their joint bits.

    The joint index takes its bits from the registers in order, so that it matches the qubit list
    ``[q for register in registers for q in register]``.
    """
    widths = [len(register) for register in registers]
    table = np.zeros(1 << sum(widths))
    for values in itertools.product(*(range(1 << width) for width in widths)):
        index, shift = 0, 0
        for value, width in zip(values, widths, strict=True):
            index |= value << shift
            shift += width
        table[index] = function(tuple(values))
    return table


def _parity_rz(
    qc: QuantumCircuit, qubits: Sequence[int], mask: int, onto: int, angle: float
) -> None:
    """``RZ(angle)`` on ``onto``, between ``CX`` ladders that add the masked qubits' parity to it."""
    sources = [qubits[position] for position in range(len(qubits)) if (mask >> position) & 1]
    for source in sources:
        qc.cx(source, onto)
    qc.rz(angle, onto)
    for source in reversed(sources):
        qc.cx(source, onto)


def apply_phase(qc: QuantumCircuit, qubits: Register, phases: np.ndarray) -> None:
    r"""Applies :math:`\lvert x \rangle \mapsto e^{-i \varphi(x)} \lvert x \rangle` on ``qubits``.

    ``phases`` holds :math:`\varphi(x)` for every value :math:`x` of the qubits. Each Walsh term
    :math:`a_S Z_S` is one ``RZ`` between two ``CX`` ladders onto the last qubit of :math:`S`, and
    the constant term is a global phase.
    """
    coefficients = walsh_coefficients(phases)
    qc.global_phase -= coefficients[0]
    for mask in range(1, len(coefficients)):
        coefficient = coefficients[mask]
        if abs(coefficient) < WALSH_TOLERANCE:
            continue
        top = mask.bit_length() - 1
        _parity_rz(qc, qubits, mask & ~(1 << top), qubits[top], 2 * coefficient)


def apply_rotation(
    qc: QuantumCircuit, qubits: Register, angles: np.ndarray, target: int, axis: str = "x"
) -> None:
    r"""Applies :math:`e^{-i \beta(x) P}` on ``target``, with :math:`\beta(x)` set by ``qubits``.

    This is a uniformly controlled rotation about ``axis`` (``"x"``, ``"y"`` or ``"z"``): on every
    value :math:`x` of ``qubits`` it rotates ``target`` by :math:`\beta(x)` = ``angles[x]``, as the
    gate :math:`e^{-i \beta(x) P}`, which is the standard rotation gate by :math:`2 \beta(x)`. The
    Walsh terms :math:`b_S Z_S \otimes P` commute, and each is one rotation between two ``CX``
    ladders onto ``target``, in the basis that turns :math:`P` into :math:`Z`.
    """
    coefficients = walsh_coefficients(angles)
    if axis == "x":
        qc.h(target)
    elif axis == "y":
        qc.sdg(target)
        qc.h(target)
    elif axis != "z":
        raise ValueError(f"unknown rotation axis {axis!r}")
    for mask in range(len(coefficients)):
        coefficient = coefficients[mask]
        if abs(coefficient) < WALSH_TOLERANCE:
            continue
        _parity_rz(qc, qubits, mask, target, 2 * coefficient)
    if axis == "x":
        qc.h(target)
    elif axis == "y":
        qc.h(target)
        qc.s(target)


def mcx_cost(num_controls: int) -> int:
    """An estimate of the ``CX`` count of a multi-controlled ``X`` once Qiskit synthesizes it.

    Measured with idle qubits around, which the synthesis borrows as auxiliaries: 6 per control
    beyond the first.
    """
    return max(1, 6 * (num_controls - 1))


def load_rotation(
    qc: QuantumCircuit,
    registers: Sequence[Register],
    angle: Callable[[tuple[int, ...]], float],
    domain: Iterable[tuple[int, ...]],
    target: int,
    axis: str,
    flag: int,
) -> None:
    r"""Applies :math:`e^{-i \beta(x) P}` on ``target``, with :math:`\beta(x)` set by ``registers``.

    ``angle`` gives :math:`\beta` for every tuple of register values; outside ``domain``, its
    tuples are taken to never occur, and the rotation there is whatever is cheapest. This picks
    the cheaper of two loaders by an estimate of their ``CX`` counts:

    - a Walsh series over all register values, as :func:`apply_rotation`, which costs about the
      number of qubits per term, and has a term per bitmask unless the angles are structured;
    - a lookup over the tuples of ``domain`` with a nonzero angle: per tuple, a multi-controlled
      ``X`` onto ``flag``, a rotation controlled by ``flag``, and the multi-controlled ``X``
      again. ``flag`` must start in zero, and it ends in zero.
    """
    if axis not in ("x", "y", "z"):
        raise ValueError(f"unknown rotation axis {axis!r}")
    qubits = [qubit for register in registers for qubit in register]
    table = tabulate(registers, angle)
    coefficients = walsh_coefficients(table)
    walsh_cost = sum(
        2 * bin(mask).count("1")
        for mask in range(len(coefficients))
        if abs(coefficients[mask]) >= WALSH_TOLERANCE
    )
    entries = [(tuple(values), angle(tuple(values))) for values in domain]
    entries = [(values, beta) for values, beta in entries if abs(beta) >= WALSH_TOLERANCE]
    lookup_cost = len(entries) * (2 * mcx_cost(len(qubits)) + 2)
    if walsh_cost <= lookup_cost:
        apply_rotation(qc, qubits, table, target, axis)
        return
    for values, beta in entries:
        selected = joint_controls(registers, values)
        mcx(qc, selected, flag)
        apply_rotation(qc, [flag], np.array([0.0, beta]), target, axis)
        mcx(qc, selected, flag)
