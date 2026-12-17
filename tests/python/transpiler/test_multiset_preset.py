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

"""Tests for the multiset layout, initialization and preset pipeline."""

from __future__ import annotations

import unittest

import numpy as np
import pytest
from qiskit.quantum_info import Statevector
from qiskit.transpiler import PassManager
from qiskit_bosons.circuit import BosonicCircuit
from qiskit_bosons.circuit.library import Evolution, InitializeModes, ModeRotation
from qiskit_bosons.mappers import MultisetSpec
from qiskit_bosons.operators import BosonOperator, ann, cre
from qiskit_bosons.transpiler import BosonicPassManager
from qiskit_bosons.transpiler.passes import (
    B2QSynthesis,
    B2QSynthesisPluginManager,
    MapperArgumentChangedWarning,
    MultisetInitializeModesSynthesis,
    RelabelModes,
)
from qiskit_bosons.transpiler.presets import generate_preset_multiset_pass_manager
from scipy.linalg import expm

from ..mappers.test_multiset import fock_states, reference_matrix, sorted_code, symmetric_basis
from .test_occupation_preset import bose_hubbard

# The register of a multiset encoding is generally wider than its number of modes, which is what the
# transitional warning of `MapperFnEvolutionSynthesis` reports.
pytestmark = pytest.mark.filterwarnings(
    f"ignore::{MapperArgumentChangedWarning.__module__}.{MapperArgumentChangedWarning.__name__}"
)

NUM_SITES = 3
MAX_TOTAL = 2  # 2 slots of 2 qubits
OCCUPATION = [1, 0, 1]
VARIANTS = ("sorted", "symmetrized")


def without_qubit_stage(spec: MultisetSpec):
    """The preset with its qubit stage emptied, so that evolution gates stay exact."""
    pass_manager = generate_preset_multiset_pass_manager(spec)
    pass_manager.qubit = PassManager()
    return pass_manager


def code_basis(variant: str, num_modes: int, max_total: int) -> np.ndarray:
    """The encoded Fock states as columns, in the order of :func:`fock_states`."""
    if variant == "symmetrized":
        return symmetric_basis(num_modes, max_total)
    states = fock_states(num_modes, max_total)
    width = max_total * num_modes.bit_length()
    basis = np.zeros((2**width, len(states)))
    for col, state in enumerate(states):
        basis[sorted_code(state, max_total), col] = 1.0
    return basis


def encoded(occupation, variant: str, max_total: int = MAX_TOTAL) -> np.ndarray:
    """The qubit state vector of a Fock state."""
    states = fock_states(len(occupation), max_total)
    return code_basis(variant, len(occupation), max_total)[:, states.index(tuple(occupation))]


def prepared(occupation, spec: MultisetSpec, num_modes: int | None = None) -> Statevector:
    """The state that the preset prepares for an ``InitializeModes`` of ``occupation``."""
    circuit = BosonicCircuit(num_modes or len(occupation))
    circuit.append(InitializeModes(occupation), circuit.modes[: len(occupation)])
    return Statevector(without_qubit_stage(spec).run(circuit))


class TestLayout(unittest.TestCase):
    def test_width_follows_each_register(self):
        """An open spec gives every register ``max_total`` slots of its own slot width."""
        pass_manager = without_qubit_stage(MultisetSpec(MAX_TOTAL, "symmetrized"))
        for num_modes, width in ((1, 2), (3, 4), (4, 6), (7, 6), (8, 8)):
            circuit = BosonicCircuit(num_modes)
            self.assertEqual(pass_manager.run(circuit).num_qubits, width)

    def test_fixed_spec_rejects_another_width(self):
        pass_manager = generate_preset_multiset_pass_manager(
            MultisetSpec(MAX_TOTAL, "sorted", num_modes=3)
        )
        with pytest.raises(ValueError):
            pass_manager.run(BosonicCircuit(2))

    def test_ancillas_follow_the_slots(self):
        """The reserved ancillas widen every register and stay idle under the mapper."""
        spec = MultisetSpec(MAX_TOTAL, "symmetrized")
        circuit = BosonicCircuit(NUM_SITES)
        circuit.append(InitializeModes(OCCUPATION), circuit.modes)
        circuit.append(Evolution(NUM_SITES, bose_hubbard(), time=0.2), circuit.modes)
        circuit = circuit.decompose()

        plain = Statevector(without_qubit_stage(spec).run(circuit)).data
        pass_manager = generate_preset_multiset_pass_manager(spec, num_ancillas=2)
        pass_manager.qubit = PassManager()
        lowered = pass_manager.run(circuit)
        self.assertEqual(lowered.num_qubits, 4 + 2)
        # the ancillas are the highest qubits, so the state is the plain one padded with zeros
        np.testing.assert_allclose(Statevector(lowered).data[: len(plain)], plain, atol=1e-10)

    def test_negative_ancillas(self):
        with pytest.raises(ValueError, match="must not be negative"):
            generate_preset_multiset_pass_manager(
                MultisetSpec(MAX_TOTAL, "sorted"), num_ancillas=-1
            )


class TestInitializeModes(unittest.TestCase):
    def test_sorted_prepares_the_basis_state(self):
        for state in fock_states(NUM_SITES, MAX_TOTAL):
            got = prepared(list(state), MultisetSpec(MAX_TOTAL, "sorted"))
            np.testing.assert_allclose(got.data, encoded(state, "sorted"), atol=1e-12)

    def test_symmetrized_prepares_the_symmetric_state(self):
        for state in fock_states(NUM_SITES, MAX_TOTAL):
            got = prepared(list(state), MultisetSpec(MAX_TOTAL, "symmetrized"))
            np.testing.assert_allclose(got.data, encoded(state, "symmetrized"), atol=1e-10)

    def test_symmetrized_with_three_slots(self):
        """A repeated label next to a distinct one and an empty slot."""
        state = (2, 0, 0)
        got = prepared(list(state), MultisetSpec(3, "symmetrized"))
        np.testing.assert_allclose(got.data, encoded(state, "symmetrized", 3), atol=1e-10)

    def test_a_single_label_needs_no_state_preparation(self):
        """The vacuum and a full single mode are one bitstring, set with ``X`` gates."""
        spec = MultisetSpec(MAX_TOTAL, "symmetrized")
        for occupation in ([0, 0, 0], [0, 2, 0]):
            circuit = BosonicCircuit(NUM_SITES)
            circuit.append(InitializeModes(occupation), circuit.modes)
            ops = without_qubit_stage(spec).run(circuit).count_ops()
            self.assertEqual(set(ops) - {"x"}, set())

    def test_uncovered_modes_are_empty(self):
        """A gate on part of the register prepares the remaining modes empty."""
        for variant in VARIANTS:
            got = prepared([1], MultisetSpec(MAX_TOTAL, variant), num_modes=NUM_SITES)
            np.testing.assert_allclose(got.data, encoded((1, 0, 0), variant), atol=1e-10)

    def test_relabeled_register(self):
        """After :class:`.RelabelModes`, the bosons sit in the modes' new positions."""
        for variant in VARIANTS:
            pass_manager = without_qubit_stage(MultisetSpec(MAX_TOTAL, variant))
            # original mode i moves to index permutation[i]
            pass_manager.optimization = BosonicPassManager([RelabelModes([2, 0, 1])])
            circuit = BosonicCircuit(NUM_SITES)
            circuit.append(InitializeModes([1, 1, 0]), circuit.modes)
            got = Statevector(pass_manager.run(circuit)).data
            np.testing.assert_allclose(got, encoded((1, 0, 1), variant), atol=1e-10)

    def test_too_many_bosons(self):
        for variant in VARIANTS:
            with pytest.raises(ValueError, match="max_total=2"):
                prepared([2, 1, 0], MultisetSpec(MAX_TOTAL, variant))

    def test_symmetrized_qubit_limit(self):
        manager = B2QSynthesisPluginManager()
        self.assertIn("Multiset", manager.method_names("InitializeModes"))

        spec = MultisetSpec(MAX_TOTAL, "symmetrized")
        circuit = BosonicCircuit(NUM_SITES)
        circuit.append(InitializeModes(OCCUPATION), circuit.modes)
        pass_manager = without_qubit_stage(spec)
        pass_manager.synthesis = B2QSynthesis(
            {"InitializeModes": MultisetInitializeModesSynthesis(spec, max_qubits=3)}
        )
        with pytest.raises(ValueError, match="max_qubits=3"):
            pass_manager.run(circuit)


class TestRecursivePreparation(unittest.TestCase):
    """The count-register recursion, with the ancillas that the layout reserves."""

    @staticmethod
    def run_with(occupation, max_total, num_ancillas, method="auto"):
        spec = MultisetSpec(max_total, "symmetrized")
        circuit = BosonicCircuit(len(occupation))
        circuit.append(InitializeModes(occupation), circuit.modes)
        pass_manager = generate_preset_multiset_pass_manager(spec, num_ancillas=num_ancillas)
        pass_manager.qubit = PassManager()
        pass_manager.synthesis = B2QSynthesis(
            {"InitializeModes": MultisetInitializeModesSynthesis(spec, method=method)}
        )
        return pass_manager.run(circuit)

    def test_every_state_with_clean_ancillas(self):
        for max_total in (2, 3):
            # the bound of the docs: at most p - 1 suffix registers, and the flag
            num_ancillas = (max_total - 1) * max_total.bit_length() + 1
            for state in fock_states(NUM_SITES, max_total):
                lowered = self.run_with(list(state), max_total, num_ancillas)
                self.assertNotIn("state_preparation", lowered.count_ops())
                got = Statevector(lowered).data
                want = encoded(state, "symmetrized", max_total)
                # the ancillas are the highest qubits, so a clean state has nothing beyond the slots
                np.testing.assert_allclose(got[: len(want)], want, atol=1e-10, err_msg=str(state))
                np.testing.assert_allclose(got[len(want) :], 0, atol=1e-10, err_msg=str(state))

    def test_auto_falls_back_without_ancillas(self):
        lowered = self.run_with(OCCUPATION, MAX_TOTAL, 0)
        self.assertIn("state_preparation", lowered.count_ops())

    def test_recursion_without_enough_ancillas(self):
        # two distinct labels and no empty slot: one suffix register of one qubit, and the flag
        with pytest.raises(ValueError, match="needs 2 ancillas, but the register has 1"):
            self.run_with(OCCUPATION, MAX_TOTAL, 1, method="recursion")

    def test_unknown_method(self):
        with pytest.raises(ValueError, match="unknown method"):
            MultisetInitializeModesSynthesis(MultisetSpec(MAX_TOTAL, "symmetrized"), method="dicke")


class TestEvolution(unittest.TestCase):
    """End to end: the lowered circuit against the exact evolution of its bosonic factors."""

    def assert_matches_the_factors(self, circuit: BosonicCircuit, variant: str, state) -> None:
        # the preset leaves a grouped evolution whole, so its factors are taken in bosonic space
        circuit = circuit.decompose()
        lowered = without_qubit_stage(MultisetSpec(MAX_TOTAL, variant)).run(circuit)
        got = Statevector(lowered).data

        # the atomic factors that the bosonic stages emit, each exponentiated exactly in Fock space
        reference = np.zeros(len(fock_states(NUM_SITES, MAX_TOTAL)), dtype=complex)
        reference[fock_states(NUM_SITES, MAX_TOTAL).index(tuple(state))] = 1.0
        for instruction in circuit._inner.data:
            gate = instruction.operation
            if not isinstance(gate, Evolution):
                continue
            # a factor acts on some of the modes, in its own local indices
            modes = [circuit.register.index(mode) for mode in instruction.qubits]
            operator = gate.operator.relabel_modes(modes)
            hamiltonian = reference_matrix(operator, NUM_SITES, MAX_TOTAL)
            reference = expm(-1j * float(gate.params[0]) * hamiltonian) @ reference

        want = code_basis(variant, NUM_SITES, MAX_TOTAL) @ reference
        np.testing.assert_allclose(got, want, atol=1e-9, err_msg=variant)

    def test_bose_hubbard(self):
        for variant in VARIANTS:
            circuit = BosonicCircuit(NUM_SITES)
            circuit.append(InitializeModes(OCCUPATION), circuit.modes)
            for _ in range(3):
                circuit.append(Evolution(NUM_SITES, bose_hubbard(), time=0.2), circuit.modes)
            self.assert_matches_the_factors(circuit, variant, OCCUPATION)

    def test_mode_rotation(self):
        """The preset breaks a mode rotation into a beamsplitter mesh, as for occupations."""
        # sends mode 0 to mode 2
        rotation = ModeRotation(np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=complex))
        for variant in VARIANTS:
            circuit = BosonicCircuit(NUM_SITES)
            circuit.append(InitializeModes([2, 0, 0]), circuit.modes)
            circuit.append(rotation, circuit.modes)
            lowered = without_qubit_stage(MultisetSpec(MAX_TOTAL, variant)).run(circuit)
            np.testing.assert_allclose(
                np.abs(Statevector(lowered).data),
                np.abs(encoded((0, 0, 2), variant)),
                atol=1e-9,
                err_msg=variant,
            )

    def test_symmetrized_refuses_number_changing_evolutions(self):
        displacement = BosonOperator.from_dict({(cre(0),): 1.0, (ann(0),): 1.0})
        circuit = BosonicCircuit(NUM_SITES)
        circuit.append(Evolution(NUM_SITES, displacement, time=0.1), circuit.modes)
        with pytest.raises(ValueError):
            generate_preset_multiset_pass_manager(MultisetSpec(MAX_TOTAL, "symmetrized")).run(
                circuit
            )

    def test_qubit_stage_synthesizes_the_circuit(self):
        circuit = BosonicCircuit(NUM_SITES)
        circuit.append(InitializeModes(OCCUPATION), circuit.modes)
        circuit.append(Evolution(NUM_SITES, bose_hubbard(), time=0.2), circuit.modes)
        basis = ["rz", "sx", "x", "cx"]
        lowered = generate_preset_multiset_pass_manager(
            MultisetSpec(MAX_TOTAL, "symmetrized"), basis_gates=basis, optimization_level=0
        ).run(circuit)
        self.assertLessEqual(set(lowered.count_ops()), set(basis))
        self.assertEqual(lowered.num_qubits, 4)
