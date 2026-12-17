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

"""Mode initialization synthesis."""

from __future__ import annotations

import math
from collections.abc import Iterator
from typing import cast

import numpy as np
from qiskit.circuit import QuantumCircuit
from qiskit.circuit.library import StatePreparation, XGate
from qiskit.converters import circuit_to_dag
from qiskit.dagcircuit import DAGCircuit, DAGOpNode

from qiskit_bosons.mappers import LevelSpec, MultisetSpec, MultisetVariant

from ... import B2QLayout
from ..utils import map_node_single_register
from . import _multiset_circuits as mc
from ._multiset_state_preparation import prepare_symmetric_state, symmetric_state_ancillas


class OccupationInitializeModesSynthesis:
    """A :class:`.B2QSynthesisPlugin` for transpiling :class:`.InitializeModes`.

    Prepares each mode's Fock state by setting the qubits of the bit pattern that the chosen
    occupation encoding assigns to that mode's occupation level. This is a plain layer of
    :class:`~qiskit.circuit.library.XGate` on the qubits the pattern sets -- no entangling gate is
    needed for a product Fock state.

    .. warning::
       This plugin makes the following assumptions, none of which it verifies:

       - **The qubits start in the all-zero state, and the gate is the first one acting on its
         modes.** The pattern is applied with ``X`` gates, so it *toggles* the qubits rather than
         setting them. A second :class:`.InitializeModes` gate on the same modes undoes the first
         one or, depending on the encoding, leaves the register in a state that no level of the
         truncation represents.
       - **All-zero is the vacuum only under the compact encodings.** Under both unary encodings the
         pattern of level 0 sets a qubit, so a mode that no :class:`.InitializeModes` gate acts on
         starts outside the one-hot subspace. Place an :class:`.InitializeModes` gate on every mode
         of such a circuit, with :meth:`.InitializeModes.vacuum` for the empty ones.
       - **The** :class:`.LevelSpec` **is the one used by the layout and the mapper.** The layout
         derives the qubit register from its spec and the mapper maps the operators with its own;
         this plugin places the pattern at the offsets of the spec it is given. If they differ, the
         qubits are set without an error, but not the qubits that the rest of the pipeline reads as
         that occupation. The preset builds all three from one spec.

    .. note::
       This plugin needs to know the **encoding** and the **truncation**, because "which qubits
       represent occupation 2" is exactly what an encoding defines. They are given by a
       :class:`.LevelSpec` passed to the constructor rather than being read off the gate: the gate
       is encoding-agnostic by design, and deferring this choice to transpile time is what lets one
       bosonic circuit be lowered under several encodings. Each mode is checked against, and placed
       at the qubit offset of, its own entry in the spec.
    """

    def __init__(self, spec: LevelSpec) -> None:
        """Initializing this plugin can be done with the arguments listed below.

        Args:
            spec: the :class:`.LevelSpec` with which the rest of the pipeline truncates and encodes
                its modes. It must be the same spec as the layout and the mapper use.
        """
        self.spec = spec
        """The :class:`.LevelSpec` placing each mode's levels onto qubits."""

    def run(self, in_node: DAGOpNode, out_dag: DAGCircuit, *, b2q_layout: B2QLayout) -> None:
        """Runs this transpilation plugin.

        Args:
            in_node: the input boson-based circuit instruction. When this plugin gets called, the
                ``in_node.op`` attribute `must` be of type :class:`.InitializeModes`.
            out_dag: the output qubit-based circuit.
            b2q_layout: the global transpilation :class:`~qiskit_bosons.transpiler.B2QLayout`
                setting.

        .. seealso::
           The documentation of :class:`.B2QSynthesisPlugin` for more detailed explanations of the
           arguments.

        Raises:
            NotImplementedError: when ``in_node`` acts on bosonic modes that are spread across
                multiple :type:`~qiskit_bosons.circuit.BosonicRegister` instances.
            ValueError: if the gate declares an occupation that the truncation of its mode cannot
                represent, or if the register has a different number of modes than :attr:`spec`
                covers.
        """
        breg_indices, qreg = map_node_single_register(in_node, b2q_layout)
        occupation = in_node.op.occupation

        # The register's width in qubits is what the layout derived from the same spec, so resolving
        # the spec against the number of modes that width stands for checks the two agree. A spec
        # with one shared cutoff is expanded to as many modes as the gate reaches.
        spec = self.spec.resolve(max(max(breg_indices, default=-1) + 1, self.spec.num_modes or 0))
        if len(qreg) < spec.total_width:
            raise ValueError(
                f"the qubit register has {len(qreg)} qubits, but the LevelSpec needs "
                f"{spec.total_width}. The layout must be derived from the same spec."
            )
        encoding = spec.encoding
        # a resolved spec always holds one cutoff per mode
        cutoffs = cast(list[int], spec.max_occupation)
        offsets = spec.offsets
        widths = spec.widths

        for local_mode, level in enumerate(occupation):
            mode = breg_indices[local_mode]
            if level > cutoffs[mode]:
                raise ValueError(
                    f"InitializeModes declares an occupation of {level} for mode {mode}, which "
                    f"exceeds the truncation max_occupation={cutoffs[mode]} this pipeline was "
                    "configured with. Raise max_occupation (and rebuild the pass manager) to "
                    "represent this state."
                )
            bits = encoding.level_to_bits(level)
            for offset in range(widths[mode]):
                if (bits >> offset) & 1:
                    out_dag.apply_operation_back(XGate(), (qreg[offsets[mode] + offset],))


class MultisetInitializeModesSynthesis:
    r"""A :class:`.B2QSynthesisPlugin` for transpiling :class:`.InitializeModes` into multiset slots.

    Prepares the Fock state that the gate declares on the slots of a :class:`.MultisetSpec`:

    - Under :attr:`.MultisetVariant.SORTED` a Fock state is a single bitstring, the labels of its
      bosons in ascending order with the empty slots last, so this is a layer of
      :class:`~qiskit.circuit.library.XGate` on the qubits that bitstring sets.
    - Under :attr:`.MultisetVariant.SYMMETRIZED` a Fock state is the symmetric superposition of all
      distinct orderings of its labels, the empty ones included. Unless all slots hold the same label
      (the vacuum, or all :math:`p` bosons in one mode), which is again a single bitstring, the
      plugin prepares that superposition in one of two exact ways, chosen by :attr:`method`:

      - ``"recursion"`` prepares the slots one after the other, each with the distribution of the
        labels that remain, as for a qudit Dicke state. The remaining counts are kept in ancilla
        registers as suffix sums, so each slot needs one rotation per distinct label, uniformly
        controlled on two count registers (:math:`O(p^2)` values). The ancillas are the ones the
        layout reserves after the slots (see :class:`.MultisetB2QLayout`), at most
        :math:`(p - 1) \lceil \log_2(p + 1) \rceil + 1` of them, and they end in zero.
      - ``"state_preparation"`` uses one Qiskit :class:`~qiskit.circuit.library.StatePreparation`
        on all qubits of the slots and needs no ancilla. Synthesizing that gate costs a number of
        ``CX`` gates exponential in the number of qubits (about 4,000 at 12 qubits, 65,000 at 16),
        so it is limited to :attr:`max_qubits` qubits. It serves as a reference for small
        registers.

      The default, ``"auto"``, uses the recursion when the register has enough ancillas, and the
      ``StatePreparation`` otherwise.

    .. warning::
       This plugin makes the following assumptions, none of which it verifies:

       - **The qubits start in the all-zero state, and the gate is the only** :class:`.InitializeModes`
         **gate on its register.** The state of a multiset encoding is not a product over the modes,
         so one gate prepares the whole register: the modes of the register that the gate does not
         act on are prepared empty. A second gate on the same register acts on qubits that are no
         longer all zero and leaves the register in a state that is not the declared one.
       - **The** :class:`.MultisetSpec` **is the one used by the layout and the mapper.** The
         preset builds all three from one spec.
    """

    def __init__(self, spec: MultisetSpec, *, max_qubits: int = 12, method: str = "auto") -> None:
        """Initializing this plugin can be done with the arguments listed below.

        Args:
            spec: the :class:`.MultisetSpec` with which the rest of the pipeline encodes its
                registers. It must be the same spec as the layout and the mapper use.
            max_qubits: the largest number of slot qubits on which a symmetrized state is prepared
                with an exact :class:`~qiskit.circuit.library.StatePreparation`. It has no effect
                under the sorted variant.
            method: how a symmetrized state is prepared: ``"recursion"``,
                ``"state_preparation"`` or ``"auto"``. It has no effect under the sorted variant.

        Raises:
            ValueError: if ``method`` is not one of the names above.
        """
        if method not in ("auto", "recursion", "state_preparation"):
            raise ValueError(
                f"unknown method {method!r}; use 'auto', 'recursion' or 'state_preparation'"
            )

        self.spec = spec
        """The :class:`.MultisetSpec` placing the bosons of a register onto slots."""

        self.max_qubits = max_qubits
        """The largest number of slot qubits on which a symmetrized state is prepared exactly."""

        self.method = method
        """How a symmetrized state is prepared: ``"recursion"``, ``"state_preparation"`` or
        ``"auto"``."""

    def run(self, in_node: DAGOpNode, out_dag: DAGCircuit, *, b2q_layout: B2QLayout) -> None:
        """Runs this transpilation plugin.

        Args:
            in_node: the input boson-based circuit instruction. When this plugin gets called, the
                ``in_node.op`` attribute `must` be of type :class:`.InitializeModes`.
            out_dag: the output qubit-based circuit.
            b2q_layout: the global transpilation :class:`~qiskit_bosons.transpiler.B2QLayout`
                setting.

        .. seealso::
           The documentation of :class:`.B2QSynthesisPlugin` for more detailed explanations of the
           arguments.

        Raises:
            NotImplementedError: when ``in_node`` acts on bosonic modes that are spread across
                multiple :type:`~qiskit_bosons.circuit.BosonicRegister` instances.
            ValueError: if the gate declares more bosons than :attr:`spec` keeps, if the register
                has a different number of modes than :attr:`spec` covers or fewer qubits than it
                needs, if the recursion needs more ancillas than the register has, or if the
                ``StatePreparation`` needs more than :attr:`max_qubits` qubits.
        """
        breg_indices, qreg = map_node_single_register(in_node, b2q_layout)
        num_modes = next(len(breg) for breg in b2q_layout if in_node.qargs[0] in breg)
        spec = self.spec.resolve(num_modes)
        width = spec.total_width
        if len(qreg) < width:
            raise ValueError(
                f"the qubit register has {len(qreg)} qubits, but the MultisetSpec needs {width}. "
                "The layout must be derived from the same spec."
            )

        occupations = [0] * num_modes
        for local_mode, count in enumerate(in_node.op.occupation):
            occupations[breg_indices[local_mode]] = count
        total = sum(occupations)
        if total > spec.max_total:
            raise ValueError(
                f"InitializeModes declares {total} bosons, which exceeds the truncation "
                f"max_total={spec.max_total} this pipeline was configured with. Raise max_total "
                "(and rebuild the pass manager) to represent this state."
            )

        num_empty = spec.max_total - total
        # label 0 is an empty slot and label i + 1 a boson in mode i, in the sorted order
        labels = [mode + 1 for mode, count in enumerate(occupations) for _ in range(count)]
        labels += [0] * num_empty
        if spec.variant == MultisetVariant.SORTED or len(set(labels)) == 1:
            # a single bitstring: the sorted one, which is also the only symmetric ordering
            for slot, label in enumerate(labels):
                for bit in range(spec.slot_width):
                    if (label >> bit) & 1:
                        out_dag.apply_operation_back(XGate(), (qreg[slot * spec.slot_width + bit],))
            return

        counts = [(0, num_empty), *((mode + 1, count) for mode, count in enumerate(occupations))]
        needed = symmetric_state_ancillas(counts)
        available = len(qreg) - width
        if self.method == "recursion" or (self.method == "auto" and available >= needed):
            slots = mc.slot_registers(spec.max_total, spec.slot_width)
            circuit = QuantumCircuit(len(qreg))
            prepare_symmetric_state(circuit, slots, counts, list(range(width, len(qreg))))
            out_dag.compose(circuit_to_dag(circuit), qubits=list(qreg))
            return

        if width > self.max_qubits:
            raise ValueError(
                f"the symmetrized state needs a StatePreparation on {width} qubits, more than "
                f"max_qubits={self.max_qubits}. Its synthesis costs a number of gates exponential "
                f"in the number of qubits; raise max_qubits to accept that cost, or reserve "
                f"{needed} ancillas (the num_ancillas argument of MultisetB2QLayout or of the "
                "preset) for the recursive preparation."
            )
        state = _symmetrized_state(occupations, num_empty, spec.slot_width)
        out_dag.apply_operation_back(StatePreparation(state), tuple(qreg[:width]))


def _symmetrized_state(occupations: list[int], num_empty: int, slot_width: int) -> np.ndarray:
    """The symmetric superposition of the distinct orderings of the labels of ``occupations``."""
    # label 0 is an empty slot and label i + 1 a boson in mode i
    counts = [num_empty, *occupations]
    orderings = list(_orderings(counts))
    state = np.zeros(2 ** (sum(counts) * slot_width), dtype=complex)
    amplitude = 1.0 / math.sqrt(len(orderings))
    for ordering in orderings:
        state[sum(label << (slot * slot_width) for slot, label in enumerate(ordering))] = amplitude
    return state


def _orderings(counts: list[int]) -> Iterator[list[int]]:
    """Every distinct sequence of labels holding label ``i`` ``counts[i]`` times."""
    if not any(counts):
        yield []
        return
    for label, count in enumerate(counts):
        if count:
            counts[label] -= 1
            for rest in _orderings(counts):
                yield [label, *rest]
            counts[label] += 1
