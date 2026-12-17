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

"""Tests for the reversible multiset circuit primitives."""

from __future__ import annotations

import itertools
import unittest

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator
from qiskit_bosons.transpiler.passes.synthesis import _multiset_circuits as mc
from scipy.linalg import expm

from ..multiset_support import pack, simulate_basis, unpack

WIDTH = 3


def sorts_after(label: int, value: int) -> bool:
    """Whether ``label`` sorts after ``value``, the empty label 0 last."""
    return label == 0 or label > value


def sorted_states(num_modes: int, num_slots: int):
    """Every sorted slot tuple: labels ascending, the empty label 0 last."""
    for total in range(num_slots + 1):
        for labels in itertools.combinations_with_replacement(range(1, num_modes + 1), total):
            yield (*labels, *([0] * (num_slots - total)))


def canonical(labels) -> tuple[int, ...]:
    """The sorted slot tuple of a multiset of labels."""
    occupied = sorted(label for label in labels if label)
    return (*occupied, *([0] * (len(labels) - len(occupied))))


class TestComparisons(unittest.TestCase):
    def test_equal_and_greater_with_controls(self):
        register, target, control = [0, 1, 2], 3, 4
        for constant in range(1, 1 << WIDTH):
            equal = QuantumCircuit(5)
            mc.flip_if_equal(equal, register, constant, target, [(control, 1)])
            greater = QuantumCircuit(5)
            mc.flip_if_greater(greater, register, constant, target, [(control, 0)])
            for value, enabled in itertools.product(range(1 << WIDTH), (0, 1)):
                state = pack([register, [control]], [value, enabled])
                flipped = unpack([[target]], simulate_basis(equal, state))[0]
                self.assertEqual(flipped, int(enabled and value == constant))
                flipped = unpack([[target]], simulate_basis(greater, state))[0]
                self.assertEqual(flipped, int(not enabled and sorts_after(value, constant)))

    def test_greater_rejects_the_empty_label(self):
        with pytest.raises(ValueError, match="at least 1"):
            mc.flip_if_greater(QuantumCircuit(4), [0, 1, 2], 0, 3)
        with pytest.raises(ValueError, match="does not fit"):
            mc.flip_if_greater(QuantumCircuit(4), [0, 1, 2], 8, 3)


class TestCounters(unittest.TestCase):
    def test_add_and_subtract(self):
        register, control = [0, 1, 2], 3
        add = QuantumCircuit(4)
        mc.add_one(add, register, [(control, 1)])
        subtract = QuantumCircuit(4)
        mc.subtract_one(subtract, register, [(control, 1)])
        for value, enabled in itertools.product(range(8), (0, 1)):
            state = pack([register, [control]], [value, enabled])
            self.assertEqual(
                unpack([register], simulate_basis(add, state))[0], (value + enabled) % 8
            )
            self.assertEqual(
                unpack([register], simulate_basis(subtract, state))[0], (value - enabled) % 8
            )

    def test_count_and_uncount(self):
        num_slots, width = 3, 2
        slots = [list(range(k * width, (k + 1) * width)) for k in range(num_slots)]
        counter = [6, 7]
        for labels in itertools.product(range(1 << width), repeat=num_slots):
            for label in range(1 << width):
                qc = QuantumCircuit(8)
                mc.count_label(qc, slots, label, counter)
                state = simulate_basis(qc, pack(slots, labels))
                self.assertEqual(unpack([counter], state)[0], labels.count(label))
                self.assertEqual(unpack(slots, state), list(labels))
                undo = QuantumCircuit(8)
                mc.uncount_label(undo, slots, label, counter)
                self.assertEqual(simulate_basis(undo, state), pack(slots, labels))


class TestInsertion(unittest.TestCase):
    NUM_MODES, NUM_SLOTS, WIDTH = 3, 3, 2

    def setUp(self):
        self.slots = [
            list(range(k * self.WIDTH, (k + 1) * self.WIDTH)) for k in range(self.NUM_SLOTS)
        ]
        self.flag = self.NUM_SLOTS * self.WIDTH
        self.control = self.flag + 1
        self.num_qubits = self.control + 1

    def test_insert_into_every_sorted_state(self):
        for label in range(1, self.NUM_MODES + 1):
            qc = QuantumCircuit(self.num_qubits)
            mc.insert_label(qc, self.slots, label, self.flag, [(self.control, 1)])
            for state in sorted_states(self.NUM_MODES, self.NUM_SLOTS):
                if state[-1] != 0:
                    continue
                for enabled in (0, 1):
                    before = pack([*self.slots, [self.control]], [*state, enabled])
                    after = simulate_basis(qc, before)
                    want = canonical([*state[:-1], label]) if enabled else state
                    self.assertEqual(tuple(unpack(self.slots, after)), want)
                    # the flag is clean, and the control is untouched
                    self.assertEqual(unpack([[self.flag], [self.control]], after), [0, enabled])

    def test_remove_undoes_insert(self):
        for label in range(1, self.NUM_MODES + 1):
            qc = QuantumCircuit(self.num_qubits)
            mc.remove_label(qc, self.slots, label, self.flag)
            for state in sorted_states(self.NUM_MODES, self.NUM_SLOTS):
                if label not in state:
                    continue
                after = simulate_basis(qc, pack(self.slots, state))
                remaining = list(state)
                remaining.remove(label)
                self.assertEqual(tuple(unpack(self.slots, after)), canonical([*remaining, 0]))
                self.assertEqual(unpack([[self.flag]], after), [0])


class TestLookup(unittest.TestCase):
    def test_flip_if_with_and_without_domain(self):
        first, second, target = [0, 1], [2, 3], 4

        def predicate(values):
            return sum(values) == 3

        full = QuantumCircuit(5)
        mc.flip_if(full, [first, second], predicate, target)
        restricted = QuantumCircuit(5)
        mc.flip_if(restricted, [first, second], predicate, target, domain=[(1, 2), (0, 0)])
        for a, b in itertools.product(range(4), repeat=2):
            state = pack([first, second], [a, b])
            self.assertEqual(unpack([[target]], simulate_basis(full, state))[0], int(a + b == 3))
            self.assertEqual(
                unpack([[target]], simulate_basis(restricted, state))[0], int((a, b) == (1, 2))
            )


class TestWalsh(unittest.TestCase):
    def test_coefficients_reconstruct_the_function(self):
        values = np.random.default_rng(1).normal(size=16)
        coefficients = mc.walsh_coefficients(values)
        rebuilt = [
            sum(coefficients[mask] * (-1) ** bin(mask & x).count("1") for mask in range(16))
            for x in range(16)
        ]
        np.testing.assert_allclose(rebuilt, values, atol=1e-12)

    def test_tabulate_orders_the_registers_by_their_bits(self):
        table = mc.tabulate([[0, 1], [2]], lambda values: 10 * values[0] + values[1])
        self.assertEqual(table[0b101], 10 * 1 + 1)
        self.assertEqual(table[0b110], 10 * 2 + 1)

    def test_phase_is_the_exact_diagonal(self):
        phases = np.random.default_rng(2).uniform(-3, 3, size=8)
        qc = QuantumCircuit(3)
        mc.apply_phase(qc, [0, 1, 2], phases)
        np.testing.assert_allclose(Operator(qc).data, np.diag(np.exp(-1j * phases)), atol=1e-12)

    def test_rotation_is_uniformly_controlled(self):
        paulis = {
            "x": np.array([[0, 1], [1, 0]], dtype=complex),
            "y": np.array([[0, -1j], [1j, 0]]),
            "z": np.diag([1.0 + 0j, -1.0]),
        }
        angles = np.random.default_rng(3).uniform(-2, 2, size=4)
        for axis, pauli in paulis.items():
            qc = QuantumCircuit(3)
            mc.apply_rotation(qc, [0, 1], angles, 2, axis)
            want = np.zeros((8, 8), dtype=complex)
            for x in range(4):
                block = expm(-1j * angles[x] * pauli)
                for t_out, t_in in itertools.product(range(2), repeat=2):
                    want[x | (t_out << 2), x | (t_in << 2)] = block[t_out, t_in]
            np.testing.assert_allclose(Operator(qc).data, want, atol=1e-12, err_msg=axis)

    def test_load_rotation_by_series_and_by_lookup(self):
        """A full domain takes the Walsh series, a single tuple the lookup; both are exact there."""
        pauli = np.array([[0, -1j], [1j, 0]])
        rng = np.random.default_rng(5)
        table = rng.uniform(-2, 2, size=(4, 4))
        everything = list(itertools.product(range(4), repeat=2))
        for domain, uses_flag in [(everything, False), ([(2, 1)], True)]:

            def angle(values, domain=domain):
                return table[values] if values in domain else 0.0

            qc = QuantumCircuit(6)
            mc.load_rotation(qc, [[0, 1], [2, 3]], angle, domain, 4, "y", 5)
            self.assertEqual(
                any(5 in [qc.find_bit(q).index for q in i.qubits] for i in qc), uses_flag
            )
            operator = Operator(qc).data
            for first, second in domain:
                x = first | (second << 2)
                block = expm(-1j * table[first, second] * pauli)
                for t_out, t_in in itertools.product(range(2), repeat=2):
                    got = operator[x | (t_out << 4), x | (t_in << 4)]
                    self.assertAlmostEqual(got, block[t_out, t_in], places=12)

    def test_load_rotation_unknown_axis(self):
        with pytest.raises(ValueError, match="unknown rotation axis"):
            mc.load_rotation(QuantumCircuit(3), [[0]], lambda values: 1.0, [(1,)], 1, "w", 2)
