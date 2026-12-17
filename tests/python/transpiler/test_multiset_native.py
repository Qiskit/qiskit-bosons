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

"""Tests for the native multiset evolution plugin."""

from __future__ import annotations

import unittest

import numpy as np
import pytest
from qiskit.quantum_info import Statevector
from qiskit.transpiler import PassManager
from qiskit_bosons.circuit import BosonicCircuit
from qiskit_bosons.circuit.library import Evolution
from qiskit_bosons.mappers import MultisetSpec
from qiskit_bosons.operators import BosonOperator, ann, cre
from qiskit_bosons.transpiler.passes import B2QSynthesisPluginManager
from qiskit_bosons.transpiler.passes.synthesis.evolution_multiset import native_multiset_ancillas
from qiskit_bosons.transpiler.presets import generate_preset_multiset_pass_manager
from scipy.linalg import expm

from ..mappers.test_multiset import reference_matrix
from .test_multiset_preset import code_basis

NUM_MODES = 3
VARIANTS = ("sorted", "symmetrized")


def native(spec: MultisetSpec, num_ancillas: int | None = None):
    """The native preset with its qubit stage emptied."""
    pass_manager = generate_preset_multiset_pass_manager(
        spec, evolution_method="Multiset", num_ancillas=num_ancillas
    )
    pass_manager.qubit = PassManager()
    return pass_manager


def lower(operator: BosonOperator, spec: MultisetSpec, time: float, num_ancillas=None):
    circuit = BosonicCircuit(NUM_MODES)
    circuit.append(Evolution(NUM_MODES, operator, time=time), circuit.modes)
    return native(spec, num_ancillas).run(circuit)


def assert_evolves_like(test, lowered, operator, variant, max_total, time, reference=None):
    """Compares the lowered circuit on every encoded Fock state with the exact evolution.

    The ancillas start and must end in zero; they are the highest qubits, so the encoded states
    sit at the front of the state vector.
    """
    basis = code_basis(variant, NUM_MODES, max_total)
    if reference is None:
        reference = expm(-1j * time * reference_matrix(operator, NUM_MODES, max_total))
    want = basis @ reference
    for column in range(basis.shape[1]):
        initial = np.zeros(2**lowered.num_qubits, dtype=complex)
        initial[: basis.shape[0]] = basis[:, column]
        got = Statevector(initial).evolve(lowered).data
        np.testing.assert_allclose(
            got[: basis.shape[0]], want[:, column], atol=1e-9, err_msg=f"{variant} {column}"
        )
        np.testing.assert_allclose(got[basis.shape[0] :], 0, atol=1e-9, err_msg="dirty ancillas")


def diagonal_operator() -> BosonOperator:
    terms = {
        (): 0.3,
        (cre(0), ann(0)): -0.7,
        (cre(2), cre(0), ann(2), ann(0)): 0.9,
    }
    for mode in range(NUM_MODES):
        terms[(cre(mode), cre(mode), ann(mode), ann(mode))] = 0.5 * (mode + 1)
    return BosonOperator.from_dict(terms)


class TestDiagonal(unittest.TestCase):
    def test_registered(self):
        self.assertIn("Multiset", B2QSynthesisPluginManager().method_names("Evolution"))

    def test_exact_on_every_state(self):
        operator = diagonal_operator()
        for variant in VARIANTS:
            for max_total in (2, 3):
                spec = MultisetSpec(max_total, variant)
                lowered = lower(operator, spec, 0.4)
                self.assertNotIn("PauliEvolution", lowered.count_ops())
                assert_evolves_like(self, lowered, operator, variant, max_total, 0.4)

    def test_groups_are_applied_in_turn(self):
        operator = diagonal_operator()
        operator.groups = [term % 2 for term in range(len(list(operator.iter_terms())))]
        spec = MultisetSpec(2, "symmetrized")
        assert_evolves_like(self, lower(operator, spec, 0.4), operator, "symmetrized", 2, 0.4)

    def test_commuting_factors_in_any_order(self):
        """Creators and annihilators may be listed in any order within their own kind."""
        operator = BosonOperator.from_dict(
            {(cre(0), cre(2), ann(0), ann(2)): 0.4, (cre(2), cre(0), ann(2), ann(0)): 0.5}
        )
        for variant in ("sorted", "symmetrized"):
            with self.subTest(variant=variant):
                lowered = lower(operator, MultisetSpec(2, variant), 0.5)
                assert_evolves_like(self, lowered, operator, variant, 2, 0.5)

    def test_subset_supports_count_once(self):
        """``n_0`` joins ``n_0 n_2``, so mode 0 is counted once."""
        pair = {(cre(2), cre(0), ann(2), ann(0)): 0.9}
        joined = BosonOperator.from_dict({(cre(0), ann(0)): -0.7, **pair})
        alone = BosonOperator.from_dict(pair)
        spec = MultisetSpec(2, "sorted")
        lowered = lower(joined, spec, 0.4)
        assert_evolves_like(self, lowered, joined, "sorted", 2, 0.4)
        # the counting is all multi-controlled X; only the phase differs between the two
        counting = {name for name in lowered.count_ops() if name.startswith(("mcx", "ccx"))}
        for name in counting:
            self.assertEqual(
                lowered.count_ops()[name], lower(alone, spec, 0.4).count_ops().get(name), name
            )

    def test_default_ancillas(self):
        spec = MultisetSpec(3, "sorted")
        lowered = lower(diagonal_operator(), spec, 0.1)
        self.assertEqual(lowered.num_qubits, 6 + native_multiset_ancillas(3))


class TestErrors(unittest.TestCase):
    def test_not_hermitian(self):
        operator = BosonOperator.from_dict({(cre(0), ann(0)): 1j})
        with pytest.raises(ValueError, match="not Hermitian"):
            lower(operator, MultisetSpec(2, "sorted"), 0.1)

    def test_not_normal_ordered(self):
        """An operator out of normal order is refused rather than reordered."""
        operator = BosonOperator.from_dict({(ann(1), cre(1)): 1.0})
        with pytest.raises(ValueError, match="normal order"):
            lower(operator, MultisetSpec(2, "sorted"), 0.5)
        lowered = lower(operator.normal_ordered(), MultisetSpec(2, "sorted"), 0.5)
        assert_evolves_like(self, lowered, operator.normal_ordered(), "sorted", 2, 0.5)

    def test_too_few_ancillas(self):
        with pytest.raises(ValueError, match="needs 4 ancillas, but the register has 3"):
            lower(diagonal_operator(), MultisetSpec(3, "sorted"), 0.1, num_ancillas=3)

    def test_off_diagonal_groups_name_the_mapper(self):
        hopping = BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (cre(1), ann(0)): 1.0})
        hopping = hopping + BosonOperator.from_dict({(cre(2), ann(2)): 1.0})
        with pytest.raises(NotImplementedError, match=r"Evolution\.MapperFn"):
            lower(hopping, MultisetSpec(2, "symmetrized"), 0.1)
