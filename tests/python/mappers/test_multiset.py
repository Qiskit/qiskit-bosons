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

"""Multiset-encoding boson-to-qubit mapper tests.

The core of this file is a *faithfulness* check: the mapped qubit operator is compared against a
dense matrix built independently from the ladder-operator definition, in the Fock basis of the states
with at most ``max_total`` bosons. The bitstring of each state is written out from the documented
conventions rather than taken from the spec, so a wrong convention shows up as a failure.

The reference truncates step by step: each ladder operator is a matrix on the truncated space, and a
term is their product. That is the documented semantics of the mapper, and the tests that compare
with a larger truncation pin where it agrees with the untruncated operator.
"""

from __future__ import annotations

import itertools
import unittest

import numpy as np
from qiskit.quantum_info import SparsePauliOp
from qiskit_bosons.mappers import MultisetSpec
from qiskit_bosons.mappers.library import multiset_encoding
from qiskit_bosons.operators import BosonOperator, ann, cre

# (num_modes, max_total) pairs, kept to at most 6 qubits
SIZES = [(1, 1), (1, 3), (2, 1), (2, 2), (3, 2), (3, 3)]


def fock_states(num_modes: int, max_total: int) -> list[tuple[int, ...]]:
    """Every occupation of ``num_modes`` modes with at most ``max_total`` bosons."""
    return [
        occupations
        for occupations in itertools.product(range(max_total + 1), repeat=num_modes)
        if sum(occupations) <= max_total
    ]


def sorted_code(occupations: tuple[int, ...], max_total: int) -> int:
    """The basis index of a state under the sorted variant, from the documented conventions."""
    width = len(occupations).bit_length()
    labels = [mode + 1 for mode, count in enumerate(occupations) for _ in range(count)]
    labels += [0] * (max_total - len(labels))
    return sum(label << (slot * width) for slot, label in enumerate(labels))


def ladder(states: list[tuple[int, ...]], mode: int, creation: bool, max_total: int) -> np.ndarray:
    """The truncated ladder operator of ``mode`` on the Fock states ``states``."""
    index = {state: i for i, state in enumerate(states)}
    matrix = np.zeros((len(states), len(states)), dtype=complex)
    for col, state in enumerate(states):
        occupation = state[mode]
        if creation:
            target = (*state[:mode], occupation + 1, *state[mode + 1 :])
            if sum(target) <= max_total:
                matrix[index[target], col] = np.sqrt(occupation + 1)
        elif occupation > 0:
            target = (*state[:mode], occupation - 1, *state[mode + 1 :])
            matrix[index[target], col] = np.sqrt(occupation)
    return matrix


def reference_matrix(op: BosonOperator, num_modes: int, max_total: int) -> np.ndarray:
    """The dense matrix of ``op`` on the Fock states, truncated step by step."""
    states = fock_states(num_modes, max_total)
    total = np.zeros((len(states), len(states)), dtype=complex)
    for term, coeff in op.iter_terms():
        matrix = np.eye(len(states), dtype=complex)
        for action, mode in term:
            matrix = matrix @ ladder(states, mode, action, max_total)
        total += coeff * matrix
    return total


def dense(observable) -> np.ndarray:
    """The dense matrix of a small mapped operator."""
    return np.asarray(SparsePauliOp.from_sparse_observable(observable).to_matrix())


def code_indices(num_modes: int, max_total: int) -> list[int]:
    """The qubit basis index of every Fock state, in reference-matrix order."""
    return [sorted_code(state, max_total) for state in fock_states(num_modes, max_total)]


def mapped_on_code_space(op: BosonOperator, num_modes: int, max_total: int) -> np.ndarray:
    """Maps ``op`` to qubits and restricts the dense result to the code space."""
    spec = MultisetSpec(max_total, "sorted", num_modes=num_modes)
    indices = code_indices(num_modes, max_total)
    return dense(multiset_encoding(op, spec))[np.ix_(indices, indices)]


def assert_faithful(op: BosonOperator, num_modes: int, max_total: int) -> None:
    """Asserts the mapped operator reproduces the reference matrix on the code space."""
    got = mapped_on_code_space(op, num_modes, max_total)
    want = reference_matrix(op, num_modes, max_total)
    np.testing.assert_allclose(got, want, atol=1e-12, err_msg=f"N={num_modes}, p={max_total}")


def operators(num_modes: int) -> dict[str, BosonOperator]:
    """A set of operators on ``num_modes`` modes, covering the shapes a term can take."""
    last = num_modes - 1
    ops = {
        "identity": BosonOperator.from_dict({(): 1.5}),
        "creation": BosonOperator.from_dict({(cre(last),): 1.0}),
        "annihilation": BosonOperator.from_dict({(ann(0),): 1.0}),
        "number": BosonOperator.from_dict({(cre(0), ann(0)): 1.0}),
        "anti_normal": BosonOperator.from_dict({(ann(0), cre(0)): 1.0}),
        "squeeze": BosonOperator.from_dict({(cre(0), cre(0)): 0.5, (ann(0), ann(0)): 0.5}),
        "cubic": BosonOperator.from_dict({(cre(0), cre(last), ann(0)): 0.25 - 0.5j}),
    }
    if num_modes > 1:
        ops["hopping"] = BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (cre(1), ann(0)): 1.0})
        ops["complex_hopping"] = BosonOperator.from_dict({(cre(1), ann(0)): 0.5 + 0.25j})
        ops["interaction"] = BosonOperator.from_dict({(cre(0), ann(0), cre(1), ann(1)): -2.0})
    if num_modes > 2:
        ops["mixed_order"] = BosonOperator.from_dict(
            {(ann(2), cre(0), cre(1), ann(2), ann(0)): 1.0, (cre(2), ann(1)): 0.3}
        )
    return ops


class TestFaithfulness(unittest.TestCase):
    """The mapped operator reproduces the truncated Fock-space matrix."""

    def test_faithful(self):
        """Every operator, at every size, agrees with the reference on the code space."""
        for num_modes, max_total in SIZES:
            for name, op in operators(num_modes).items():
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    assert_faithful(op, num_modes, max_total)

    def test_zero_outside_the_code_space(self):
        """Every row and column of a bitstring that is not a state vanishes."""
        for num_modes, max_total in SIZES:
            spec = MultisetSpec(max_total, "sorted", num_modes=num_modes)
            outside = sorted(
                set(range(2**spec.total_width)) - set(code_indices(num_modes, max_total))
            )
            for name, op in operators(num_modes).items():
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    matrix = dense(multiset_encoding(op, spec))
                    np.testing.assert_allclose(matrix[outside, :], 0, atol=1e-12)
                    np.testing.assert_allclose(matrix[:, outside], 0, atol=1e-12)

    def test_hermitian_operator_has_real_coefficients(self):
        """A Hermitian operator maps to Paulis with real coefficients, as an evolution needs."""
        for num_modes, max_total in [(2, 2), (3, 3)]:
            spec = MultisetSpec(max_total, "sorted", num_modes=num_modes)
            for name in ("hopping", "squeeze", "number"):
                op = operators(num_modes)[name]
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    paulis = SparsePauliOp.from_sparse_observable(multiset_encoding(op, spec))
                    self.assertLess(np.max(np.abs(paulis.simplify().coeffs.imag)), 1e-12)


class TestTruncation(unittest.TestCase):
    """Where the truncation agrees with the untruncated operator, and where it does not."""

    @staticmethod
    def untruncated(op: BosonOperator, num_modes: int, max_total: int, margin: int = 3):
        """The operator built in a larger truncation, restricted to the smaller one."""
        large = reference_matrix(op, num_modes, max_total + margin)
        states = fock_states(num_modes, max_total + margin)
        keep = [i for i, state in enumerate(states) if sum(state) <= max_total]
        return large[np.ix_(keep, keep)]

    def test_normal_ordered_number_conserving_is_exact(self):
        """A number-conserving operator in normal order maps without any defect."""
        for num_modes, max_total in SIZES:
            for name in ("number", "hopping", "interaction"):
                op = operators(num_modes).get(name)
                if op is None:
                    continue
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    np.testing.assert_allclose(
                        mapped_on_code_space(op, num_modes, max_total),
                        self.untruncated(op, num_modes, max_total),
                        atol=1e-12,
                    )

    def test_anti_normal_order_has_a_top_sector_defect(self):
        """`b b^dagger` differs from `b^dagger b + 1` exactly on the top sector."""
        for num_modes, max_total in SIZES:
            anti = operators(num_modes)["anti_normal"]
            normal = BosonOperator.from_dict({(cre(0), ann(0)): 1.0, (): 1.0})
            with self.subTest(num_modes=num_modes, max_total=max_total):
                difference = mapped_on_code_space(normal, num_modes, max_total) - (
                    mapped_on_code_space(anti, num_modes, max_total)
                )
                states = fock_states(num_modes, max_total)
                # b^dagger_0 leaves the truncation on every state of the top sector
                expected = np.diag(
                    [state[0] + 1.0 if sum(state) == max_total else 0.0 for state in states]
                )
                np.testing.assert_allclose(difference, expected, atol=1e-12)

    def test_number_changing_is_exact_below_the_top(self):
        """A creation operator is exact on every sector below the top, and drops the top."""
        for num_modes, max_total in SIZES:
            op = operators(num_modes)["creation"]
            with self.subTest(num_modes=num_modes, max_total=max_total):
                states = fock_states(num_modes, max_total)
                below = [i for i, state in enumerate(states) if sum(state) < max_total]
                got = mapped_on_code_space(op, num_modes, max_total)
                want = self.untruncated(op, num_modes, max_total)
                np.testing.assert_allclose(got[:, below], want[:, below], atol=1e-12)
                top = [i for i, state in enumerate(states) if sum(state) == max_total]
                np.testing.assert_allclose(got[:, top], 0, atol=1e-12)


class TestLayout(unittest.TestCase):
    """The register the mapper builds."""

    def test_documented_example(self):
        """The number operator of the docstring."""
        spec = MultisetSpec(2, "sorted", num_modes=2)
        n0 = BosonOperator.from_dict({(cre(0), ann(0)): 1.0})
        terms = sorted(multiset_encoding(n0, spec).to_sparse_list())
        # `to_sparse_list` lists the qubits of a label from qubit 0 up
        self.assertEqual(
            [(label, indices, round(coeff.real, 6)) for label, indices, coeff in terms],
            [
                ("1000", [0, 1, 2, 3], 1.0),
                ("1001", [0, 1, 2, 3], 1.0),
                ("1010", [0, 1, 2, 3], 2.0),
            ],
        )
        decoded = sorted(
            (spec.bitstring_to_occupations(label[::-1]), round(coeff.real, 6))
            for label, _, coeff in terms
        )
        self.assertEqual(decoded, [([1, 0], 1.0), ([1, 1], 1.0), ([2, 0], 2.0)])

    def test_open_spec_follows_the_operator(self):
        """An open spec is applied to the modes the operator needs."""
        op = BosonOperator.from_dict({(cre(2), ann(0)): 1.0})
        obs = multiset_encoding(op, MultisetSpec(3, "sorted"))
        self.assertEqual(obs.num_qubits, MultisetSpec(3, "sorted", num_modes=3).total_width)
        self.assertEqual(obs, multiset_encoding(op, MultisetSpec(3, "sorted", num_modes=3)))

    def test_fixed_spec_keeps_its_modes(self):
        """A fixed spec keeps all of its modes, so its slots may be wider than the operator needs."""
        op = BosonOperator.from_dict({(cre(0), ann(0)): 1.0})
        obs = multiset_encoding(op, MultisetSpec(2, "sorted", num_modes=4))
        self.assertEqual(obs.num_qubits, 6)

    def test_fixed_spec_too_few_modes(self):
        """A fixed spec must cover every mode the operator acts on."""
        op = BosonOperator.from_dict({(cre(2),): 1.0})
        with self.assertRaises(ValueError):
            multiset_encoding(op, MultisetSpec(2, "sorted", num_modes=2))

    def test_surplus_qubits_are_idle(self):
        """A wider register leaves the surplus qubits at the end, idle."""
        op = operators(2)["hopping"]
        spec = MultisetSpec(2, "sorted", num_modes=2)
        narrow = multiset_encoding(op, spec)
        wide = multiset_encoding(op, spec, num_qubits=narrow.num_qubits + 2)
        self.assertEqual(wide.num_qubits, narrow.num_qubits + 2)
        np.testing.assert_allclose(dense(wide), np.kron(np.eye(4), dense(narrow)), atol=1e-12)

    def test_too_few_qubits(self):
        """A register narrower than the slots raises."""
        op = operators(2)["hopping"]
        with self.assertRaises(ValueError):
            multiset_encoding(op, MultisetSpec(2, "sorted", num_modes=2), num_qubits=3)

    def test_zero_operator(self):
        """The zero operator maps to zero."""
        obs = multiset_encoding(BosonOperator.zero(), MultisetSpec(2, "sorted", num_modes=2))
        self.assertEqual(obs.num_qubits, 4)
        self.assertEqual(len(obs.coeffs), 0)


def symmetric_basis(num_modes: int, max_total: int) -> np.ndarray:
    """The symmetrized Fock states as columns, in reference-matrix order.

    Each is the normalized sum over the distinct orderings of its labels, the empty ones included,
    with the bitstring of an ordering written out from the documented conventions.
    """
    width = num_modes.bit_length()
    states = fock_states(num_modes, max_total)
    basis = np.zeros((2 ** (max_total * width), len(states)))
    for col, state in enumerate(states):
        labels = [mode + 1 for mode, count in enumerate(state) for _ in range(count)]
        labels += [0] * (max_total - len(labels))
        orderings = set(itertools.permutations(labels))
        for ordering in orderings:
            code = sum(label << (slot * width) for slot, label in enumerate(ordering))
            basis[code, col] = 1.0 / np.sqrt(len(orderings))
    return basis


def conserving_operators(num_modes: int) -> dict[str, BosonOperator]:
    """Number-conserving operators on ``num_modes`` modes, in and out of normal order."""
    ops = {
        name: op
        for name, op in operators(num_modes).items()
        if name
        in ("identity", "number", "anti_normal", "hopping", "complex_hopping", "interaction")
    }
    ops["self_interaction"] = BosonOperator.from_dict({(cre(0), cre(0), ann(0), ann(0)): 0.5})
    ops["out_of_order"] = BosonOperator.from_dict(
        {(ann(0), cre(0), ann(0), cre(0)): 1.0, (ann(num_modes - 1), cre(0)): 0.5 - 0.5j}
    )
    if num_modes > 2:
        ops["two_body_hopping"] = BosonOperator.from_dict(
            {(cre(0), cre(2), ann(1), ann(1)): 1.0, (cre(1), cre(1), ann(2), ann(0)): 1.0}
        )
    return ops


class TestSymmetrized(unittest.TestCase):
    """The symmetrized variant, on the symmetric subspace."""

    def test_faithful_and_exact(self):
        """On the symmetric subspace, the mapped operator is the untruncated one, at every sector."""
        for num_modes, max_total in SIZES:
            spec = MultisetSpec(max_total, "symmetrized", num_modes=num_modes)
            basis = symmetric_basis(num_modes, max_total)
            for name, op in conserving_operators(num_modes).items():
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    matrix = dense(multiset_encoding(op.normal_ordered(), spec))
                    np.testing.assert_allclose(
                        basis.T @ matrix @ basis,
                        TestTruncation.untruncated(op, num_modes, max_total),
                        atol=1e-12,
                    )

    def test_symmetric_subspace_is_invariant(self):
        """The mapped operator maps the symmetric subspace to itself."""
        for num_modes, max_total in SIZES:
            spec = MultisetSpec(max_total, "symmetrized", num_modes=num_modes)
            basis = symmetric_basis(num_modes, max_total)
            projector = basis @ basis.T
            for name, op in conserving_operators(num_modes).items():
                with self.subTest(op=name, num_modes=num_modes, max_total=max_total):
                    image = dense(multiset_encoding(op.normal_ordered(), spec)) @ basis
                    np.testing.assert_allclose(image, projector @ image, atol=1e-12)

    def test_not_normal_ordered_raises(self):
        """An operator out of normal order is refused rather than reordered, whichever term is."""
        spec = MultisetSpec(2, "symmetrized", num_modes=2)
        for op in (
            BosonOperator.from_dict({(ann(0), cre(0)): 1.0}),
            BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (ann(1), cre(0)): 1.0}),
        ):
            with self.subTest(op=op):
                with self.assertRaisesRegex(ValueError, "normal order"):
                    multiset_encoding(op, spec)
                # the normal-ordered operator maps
                multiset_encoding(op.normal_ordered(), spec)

    def test_term_counts(self):
        """A one-body term has one slot term per slot, a two-body one per ordered pair of slots."""
        for max_total in (1, 2, 3):
            spec = MultisetSpec(max_total, "symmetrized", num_modes=3)
            with self.subTest(max_total=max_total):
                number = BosonOperator.from_dict({(cre(0), ann(0)): 1.0})
                self.assertEqual(len(multiset_encoding(number, spec).coeffs), max_total)
                # distinct modes: the two orders of a pair of slots are different terms
                pair = BosonOperator.from_dict({(cre(0), cre(1), ann(1), ann(0)): 1.0})
                self.assertEqual(
                    len(multiset_encoding(pair, spec).coeffs), max_total * (max_total - 1)
                )

    def test_number_changing_raises(self):
        """An operator that changes the boson number is refused, whichever term does it."""
        spec = MultisetSpec(2, "symmetrized", num_modes=2)
        for op in (
            operators(2)["creation"],
            operators(2)["squeeze"],
            BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (ann(0),): 1e-3}),
        ):
            with self.subTest(op=op), self.assertRaises(ValueError):
                multiset_encoding(op, spec)

    def test_layout(self):
        """The register is laid out as for the sorted variant."""
        op = operators(3)["hopping"]
        obs = multiset_encoding(op, MultisetSpec(3, "symmetrized"))
        self.assertEqual(obs.num_qubits, MultisetSpec(3, "symmetrized", num_modes=2).total_width)
        wide = multiset_encoding(op, MultisetSpec(3, "symmetrized"), num_qubits=obs.num_qubits + 1)
        np.testing.assert_allclose(dense(wide), np.kron(np.eye(2), dense(obs)), atol=1e-12)
