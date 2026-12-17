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
from qiskit_bosons.transpiler.passes.synthesis.evolution_multiset import (
    apply_word,
    native_multiset_ancillas,
    parity_class,
    word_needs_split,
)
from qiskit_bosons.transpiler.presets import generate_preset_multiset_pass_manager
from scipy.linalg import expm

from ..mappers.test_multiset import fock_states, reference_matrix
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
    got = evolve_columns(lowered, basis)
    for column in range(basis.shape[1]):
        np.testing.assert_allclose(
            got[: basis.shape[0], column],
            want[:, column],
            atol=1e-9,
            err_msg=f"{variant} {column}",
        )
    np.testing.assert_allclose(got[basis.shape[0] :], 0, atol=1e-9, err_msg="dirty ancillas")


def evolve_columns(lowered, basis: np.ndarray) -> np.ndarray:
    """Evolves every column of ``basis``, padded with clean ancillas."""
    columns = []
    for column in basis.T:
        initial = np.zeros(2**lowered.num_qubits, dtype=complex)
        initial[: basis.shape[0]] = column
        columns.append(Statevector(initial).evolve(lowered).data)
    return np.array(columns).T


def diagonal_operator() -> BosonOperator:
    terms = {
        (): 0.3,
        (cre(0), ann(0)): -0.7,
        (cre(2), cre(0), ann(2), ann(0)): 0.9,
    }
    for mode in range(NUM_MODES):
        terms[(cre(mode), cre(mode), ann(mode), ann(mode))] = 0.5 * (mode + 1)
    return BosonOperator.from_dict(terms)


def word_pair(word, coeff) -> BosonOperator:
    """``c X + c^* X^dagger`` for a word given as ladder operators."""
    adjoint = tuple((not is_creation, mode) for is_creation, mode in reversed(word))
    return BosonOperator.from_dict({word: coeff, adjoint: np.conj(coeff)})


def evolve_repeatedly(operator: BosonOperator, time: float, reps: int) -> BosonicCircuit:
    circuit = BosonicCircuit(NUM_MODES)
    for _ in range(reps):
        circuit.append(Evolution(NUM_MODES, operator, time=time / reps), circuit.modes)
    return circuit


def two_class_reference(word, coeff, parity_mode, max_total, time) -> np.ndarray:
    """The product of the evolutions of the two parity classes of a word's links, class 0 first.

    A link's class is the parity of the lower occupation of ``parity_mode`` on its two states.
    """
    states = fock_states(NUM_MODES, max_total)
    step = sum(1 if is_creation else -1 for is_creation, mode in word if mode == parity_mode)
    classes = [np.zeros((len(states), len(states)), dtype=complex) for _ in range(2)]
    for column, state in enumerate(states):
        action = apply_word(word, dict(enumerate(state)), max_total)
        if action is None:
            continue
        amplitude, occupation = action
        target = tuple(occupation.get(mode, 0) for mode in range(NUM_MODES))
        row = states.index(target)
        lower_occupation = min(state[parity_mode], target[parity_mode])
        hamiltonian = classes[parity_class(lower_occupation, step)]
        hamiltonian[row, column] += coeff * amplitude
        hamiltonian[column, row] += np.conj(coeff) * amplitude
    return expm(-1j * time * classes[1]) @ expm(-1j * time * classes[0])


class TestSortedWordPair(unittest.TestCase):
    """A word and its adjoint under the sorted variant."""

    def test_disjoint_links_are_exact(self):
        """Words that cannot act twice within two bosons; both change the total."""
        words = [
            ((cre(1), cre(2), ann(0)), 0.6 + 0.3j),
            ((cre(0), cre(0), ann(1)), 0.5 - 0.2j),
        ]
        for word, coeff in words:
            with self.subTest(word=word):
                self.assertFalse(word_needs_split(word, 2))
                operator = word_pair(word, coeff)
                lowered = lower(operator, MultisetSpec(2, "sorted"), 0.7)
                assert_evolves_like(self, lowered, operator, "sorted", 2, 0.7)

    def test_chains_split_into_two_classes(self):
        """Each repetition is exactly the product of the two classes' evolutions."""
        cases = [
            ((cre(0), ann(1)), 0.8 + 0.4j, 0, 2),
            ((cre(0),), 0.7j, 0, 2),
            ((cre(2), ann(0)), 0.3, 0, 3),
        ]
        for word, coeff, parity_mode, max_total in cases:
            with self.subTest(word=word):
                self.assertTrue(word_needs_split(word, max_total))
                operator = word_pair(word, coeff)
                # two counters, a flag and the branch qubit
                lowered = lower(operator, MultisetSpec(max_total, "sorted"), 0.7, 6)
                reference = two_class_reference(word, coeff, parity_mode, max_total, 0.7)
                assert_evolves_like(self, lowered, operator, "sorted", max_total, 0.7, reference)

    def test_adjoint_first(self):
        """A group that holds the word lowering the boson number first evolves the same way."""
        # disjoint links: the adjoint of b+_2 b+_1 b_0, which cannot act twice within two bosons
        operator = word_pair((cre(0), ann(2), ann(1)), 0.6 - 0.3j)
        lowered = lower(operator, MultisetSpec(2, "sorted"), 0.7)
        assert_evolves_like(self, lowered, operator, "sorted", 2, 0.7)
        # chains: c* b_0 + c b+_0 splits into the classes of b+_0
        operator = word_pair((ann(0),), 0.7j)
        lowered = lower(operator, MultisetSpec(2, "sorted"), 0.7, 6)
        reference = two_class_reference((cre(0),), -0.7j, 0, 2, 0.7)
        assert_evolves_like(self, lowered, operator, "sorted", 2, 0.7, reference)

    def test_parity_class(self):
        self.assertEqual([parity_class(n, 2) for n in range(6)], [0, 0, 1, 1, 0, 0])
        self.assertEqual([parity_class(n, -1) for n in range(4)], [0, 1, 0, 1])
        with pytest.raises(ValueError):
            parity_class(1, 0)

    def test_split_converges_with_repetitions(self):
        operator = word_pair((cre(0), ann(1)), 0.8 + 0.4j)
        spec = MultisetSpec(2, "sorted")
        basis = code_basis("sorted", NUM_MODES, 2)
        want = basis @ expm(-0.7j * reference_matrix(operator, NUM_MODES, 2))
        errors = []
        for reps in (1, 4):
            lowered = native(spec, 6).run(evolve_repeatedly(operator, 0.7, reps))
            got = evolve_columns(lowered, basis)[: basis.shape[0]]
            errors.append(np.abs(got - want).max())
        self.assertLess(errors[1], errors[0] / 3)


class TestBoseHubbard(unittest.TestCase):
    """One Trotter step: the diagonal group, then one group per hopping link."""

    @staticmethod
    def groups() -> list[BosonOperator]:
        return [diagonal_operator()] + [
            word_pair((cre(i + 1), ann(i)), -1.0) for i in range(NUM_MODES - 1)
        ]

    @classmethod
    def step(cls) -> BosonOperator:
        groups = cls.groups()
        operator = groups[0]
        labels = [0] * len(list(groups[0].iter_terms()))
        for index, group in enumerate(groups[1:], start=1):
            operator = operator + group
            labels += [index] * len(list(group.iter_terms()))
        operator.groups = labels
        return operator

    def test_symmetrized_step_is_the_product_of_its_groups(self):
        reference = np.eye(len(fock_states(NUM_MODES, 2)), dtype=complex)
        for group in self.groups():
            reference = expm(-0.3j * reference_matrix(group, NUM_MODES, 2)) @ reference
        lowered = lower(self.step(), MultisetSpec(2, "symmetrized"), 0.3, num_ancillas=4)
        self.assertNotIn("PauliEvolution", lowered.count_ops())
        assert_evolves_like(self, lowered, self.step(), "symmetrized", 2, 0.3, reference)

    def test_sorted_step_needs_no_pauli_evolution(self):
        lowered = lower(self.step(), MultisetSpec(2, "sorted"), 0.3, num_ancillas=6)
        self.assertNotIn("PauliEvolution", lowered.count_ops())
        self.assertEqual(lowered.num_qubits, 4 + 6)


class TestSymmetrizedHopping(unittest.TestCase):
    def test_exact_on_the_symmetric_states(self):
        for word, coeff in [((cre(0), ann(1)), 0.8 + 0.4j), ((cre(2), ann(0)), -0.5j)]:
            for max_total in (2, 3):
                with self.subTest(word=word, max_total=max_total):
                    operator = word_pair(word, coeff)
                    lowered = lower(operator, MultisetSpec(max_total, "symmetrized"), 0.7, 1)
                    self.assertEqual(lowered.num_qubits, 2 * max_total + 1)
                    assert_evolves_like(self, lowered, operator, "symmetrized", max_total, 0.7)

    def test_two_body_words_are_not_supported(self):
        operator = word_pair((cre(1), cre(1), ann(0), ann(0)), 0.5)
        with pytest.raises(NotImplementedError, match="one-body word"):
            lower(operator, MultisetSpec(2, "symmetrized"), 0.1)


class TestDiagonal(unittest.TestCase):
    def test_registered(self):
        self.assertIn("Multiset", B2QSynthesisPluginManager().method_names("Evolution"))

    def test_exact_on_every_state(self):
        operator = diagonal_operator()
        for variant in VARIANTS:
            for max_total in (2, 3):
                spec = MultisetSpec(max_total, variant)
                # two counters for the terms on two modes
                lowered = lower(operator, spec, 0.4, num_ancillas=4)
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

    def test_word_pair_not_hermitian(self):
        operator = BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (cre(1), ann(0)): 2.0})
        with pytest.raises(ValueError, match="not Hermitian"):
            lower(operator, MultisetSpec(2, "sorted"), 0.1)

    def test_word_without_its_adjoint(self):
        operator = BosonOperator.from_dict({(cre(0), ann(1)): 1.0})
        for variant in VARIANTS:
            with pytest.raises(ValueError, match="without its adjoint"):
                lower(operator, MultisetSpec(2, variant), 0.1)

    def test_word_pair_too_few_ancillas(self):
        operator = word_pair((cre(0), ann(1)), 1.0)
        with pytest.raises(ValueError, match="needs 6 ancillas, but the register has 5"):
            lower(operator, MultisetSpec(2, "sorted"), 0.1, num_ancillas=5)
        with pytest.raises(ValueError, match="needs 1 ancillas, but the register has 0"):
            lower(operator, MultisetSpec(2, "symmetrized"), 0.1, num_ancillas=0)
