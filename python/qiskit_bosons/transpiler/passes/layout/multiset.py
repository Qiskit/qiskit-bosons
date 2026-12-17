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

"""A multiset-encoding boson-to-qubit layout."""

from __future__ import annotations

from qiskit.circuit import QuantumRegister

from qiskit_bosons.circuit import BosonicDAGCircuit
from qiskit_bosons.mappers import MultisetSpec

from ... import B2QLayout, BosonicDAGCircuitPass


class MultisetB2QLayout(BosonicDAGCircuitPass):
    r"""Maps a register of bosonic modes to the slots a :class:`.MultisetSpec` stores it in.

    A register of :math:`N` modes, truncated to at most :math:`p` bosons in total, is stored in
    :math:`p` slots of :math:`w = \lceil \log_2(N + 1) \rceil` qubits each, so it is mapped to a qubit
    register of :attr:`.MultisetSpec.total_width` :math:`= p \, w` qubits. Unlike an occupation
    encoding, no qubit belongs to any one mode: every slot can hold a boson of every mode.

    Like :class:`.OccupationB2QLayout`, this derives the registers from the circuit being transpiled,
    so one pass manager serves circuits of different widths as long as :attr:`spec` leaves the
    number of modes open.

    .. note::
       All modes share the slots and the one cutoff :math:`p` of the total boson number, so
       reordering the modes with :class:`.RelabelModes` cannot attach a truncation to the wrong
       mode, and this pass accepts a relabeled circuit.

    .. rubric:: Ancillas

    The native multiset synthesis plugins compute occupations and comparisons into helper qubits.
    This layout reserves :attr:`num_ancillas` of them per register, right after the slots: qubits
    :attr:`.MultisetSpec.total_width` onward. Every plugin returns them to zero, so the plugins can
    share them. A plugin that only maps operators leaves them idle, like any surplus qubit of a
    register.
    """

    def __init__(self, spec: MultisetSpec, *, num_ancillas: int = 0) -> None:
        """Initializing this transpiler pass can be done with the arguments listed below.

        Args:
            spec: the :class:`.MultisetSpec` with the cutoff of the total boson number and the
                variant. A spec that fixes the number of modes only supports circuits whose
                registers have exactly that many modes.
            num_ancillas: the number of helper qubits reserved after the slots of every register.

        Raises:
            ValueError: if ``num_ancillas`` is negative.
        """
        super().__init__()

        if num_ancillas < 0:
            raise ValueError(f"the number of ancillas must not be negative, not {num_ancillas}")

        self.spec = spec
        """The :class:`.MultisetSpec` this layout is derived from."""

        self.num_ancillas = num_ancillas
        """The number of helper qubits reserved after the slots of every register."""

    def run(self, dag: BosonicDAGCircuit) -> BosonicDAGCircuit:
        """Runs this analysis pass.

        Args:
            dag: the DAG circuit representation of a :class:`.BosonicCircuit`.

        Returns:
            The unchanged input. But the :attr:`.property_set` of this transpilation pipeline will
            be updated.

        Raises:
            ValueError: if a register has a different number of modes than :attr:`spec` covers.
        """
        layout: B2QLayout = {}
        for breg in dag.qregs.values():
            # resolving checks the number of modes of a spec that fixes it
            width = self.spec.resolve(len(breg)).total_width
            layout[breg] = QuantumRegister(width + self.num_ancillas, "q")

        self.property_set["b2q_layout"] = layout

        return dag
