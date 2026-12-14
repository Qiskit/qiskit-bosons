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

r"""The count-register preparation of symmetrized multiset states.

This module is private. Under the symmetrized variant a Fock state is the uniform superposition of
the distinct orderings of its labels on the :math:`p` slots, a qudit Dicke state
:math:`\lvert D^p(k) \rangle` whose level counts :math:`k` are the occupations plus the number of
empty slots. It obeys the recursion

.. math::

   \lvert D^n(k) \rangle = \sum_s \sqrt{k_s / n} \, \lvert D^{n-1}(k - e_s) \rangle \otimes
   \lvert s \rangle \, ,

so the slots can be prepared one after the other, each with the label distribution
:math:`k_s / n` of the counts that remain. The counts are kept in ancilla registers, as the suffix
sums :math:`S_j = \sum_{i \geq j} k_{l_i}` over the distinct labels :math:`l_1, \ldots, l_d`.

Every slot starts in :math:`l_1`, and for :math:`j = d, \ldots, 2` a two-level rotation moves the
amplitude :math:`\sqrt{k_{l_j} / n}` from :math:`l_1` to :math:`l_j`. With
:math:`R_j = n - S_{j+1}` the amplitude still on :math:`l_1` before step :math:`j`, its angle
obeys :math:`\sin^2(\theta / 2) = (S_j - S_{j+1}) / R_j`, a function of two registers only, so each
rotation is uniformly controlled on :math:`O(p^2)` values. The slot's label then decrements the
suffix sums it belongs to. Every branch decrements the counts by exactly the state's multiset, so
all registers end at zero.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

from qiskit.circuit import QuantumCircuit

from . import _multiset_circuits as mc


def _distinct(counts: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    return [(label, count) for label, count in counts if count > 0]


def _suffix_sums(counts: list[tuple[int, int]]) -> list[int]:
    r"""The suffix sums :math:`S_2, \ldots, S_d` of the counts."""
    return [sum(count for _, count in counts[j:]) for j in range(1, len(counts))]


def symmetric_state_ancillas(counts: Sequence[tuple[int, int]]) -> int:
    """The number of ancillas that :func:`prepare_symmetric_state` needs for ``counts``.

    One register per suffix sum, wide enough for its initial value, and one flag. On :math:`p`
    slots there are at most :math:`p - 1` suffix sums, each at most :math:`p - 1`.
    """
    return sum(total.bit_length() for total in _suffix_sums(_distinct(counts))) + 1


def prepare_symmetric_state(
    qc: QuantumCircuit,
    slots: Sequence[mc.Register],
    counts: Sequence[tuple[int, int]],
    ancillas: Sequence[int],
) -> None:
    """Prepares the symmetric superposition of the orderings of a multiset of labels.

    Args:
        qc: the circuit to append to; the slots and ancillas must start in zero.
        slots: the registers of the slots.
        counts: ``(label, count)`` pairs whose counts add up to the number of slots; label 0 is
            the empty slot.
        ancillas: at least :func:`symmetric_state_ancillas` helper qubits, returned to zero.
    """
    distinct = _distinct(counts)
    num_slots = len(slots)
    if sum(count for _, count in distinct) != num_slots:
        raise ValueError("the counts must add up to the number of slots")
    mc.need_ancillas(
        ancillas, symmetric_state_ancillas(distinct), "the recursive preparation of this state"
    )

    labels = [label for label, _ in distinct]
    initial = _suffix_sums(distinct)
    # suffix[t] is the register of S_{t+2}, the count of the labels from l_{t+2} on (1-based, as in
    # the docs), so label l_{j+1} (0-based labels[j]) belongs to suffix[:j]
    suffix: list[list[int]] = []
    position = 0
    for total in initial:
        suffix.append(list(ancillas[position : position + total.bit_length()]))
        position += total.bit_length()
    flag = ancillas[position]

    for register, total in zip(suffix, initial, strict=True):
        mc.load_value(qc, register, total)

    base = labels[0]
    for index, slot in enumerate(slots):
        remaining = num_slots - index
        mc.load_value(qc, slot, base)
        for j in range(len(labels) - 1, 0, -1):
            following = suffix[j] if j < len(suffix) else None
            _move_amplitude(qc, slot, base, labels[j], suffix[j - 1], following, remaining, flag)
        for j in range(1, len(labels)):
            for register in suffix[:j]:
                mc.subtract_one(qc, register, mc.register_controls(slot, labels[j]))


def _move_amplitude(
    qc: QuantumCircuit,
    slot: mc.Register,
    base: int,
    label: int,
    current: mc.Register,
    following: mc.Register | None,
    remaining: int,
    flag: int,
) -> None:
    """Rotates amplitude from ``base`` to ``label`` on one slot, by the counts that remain.

    ``current`` holds the suffix sum that starts at ``label``, and ``following`` the next one, or
    ``None`` for the last label.
    """
    with mc.two_level_frame(qc, slot, base, label) as frame:
        registers = [current, *([following] if following is not None else [])]
        if frame.rest:
            mc.flip_if_equal(qc, frame.rest, frame.rest_value, flag)
            registers = [[flag], *registers]

        def angle(values: tuple[int, ...]) -> float:
            if frame.rest:
                if not values[0]:
                    return 0.0
                values = values[1:]
            count_from = values[0]
            count_after = values[1] if following is not None else 0
            count, room = count_from - count_after, remaining - count_after
            if count <= 0 or room <= 0 or count > room:
                return 0.0
            return frame.sign * math.asin(math.sqrt(count / room))

        qubits = [qubit for register in registers for qubit in register]
        mc.apply_rotation(qc, qubits, mc.tabulate(registers, angle), frame.pivot, "y")

        if frame.rest:
            mc.flip_if_equal(qc, frame.rest, frame.rest_value, flag)
