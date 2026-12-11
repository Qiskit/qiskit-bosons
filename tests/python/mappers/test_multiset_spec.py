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

"""Tests for the multiset spec and its conventions.

The expected bitstrings are written out from the documented conventions (mode ``i`` is label
``i + 1``, label ``0`` is an empty slot, labels ascending with the empty slots last, little-endian
within a slot, slot 0 on the lowest qubits), not derived from the implementation.
"""

from __future__ import annotations

import itertools
import pickle
import unittest

from qiskit_bosons.mappers import MultisetSpec, MultisetVariant


def expected_bitstring(occupations: list[int], max_total: int) -> str:
    """The bitstring of a Fock state under the sorted variant, from the conventions."""
    width = len(occupations).bit_length()
    labels = [mode + 1 for mode, count in enumerate(occupations) for _ in range(count)]
    labels += [0] * (max_total - len(labels))
    # slot 0 on the lowest qubits, each label little-endian; Qiskit prints the highest qubit first
    bits = [(label >> q) & 1 for label in labels for q in range(width)]
    return "".join(str(bit) for bit in reversed(bits))


class TestMultisetVariant(unittest.TestCase):
    """Tests for the variant enum."""

    def test_names(self):
        """Each variant has a name it can be looked up by."""
        for variant in (MultisetVariant.SORTED, MultisetVariant.SYMMETRIZED):
            with self.subTest(variant=variant):
                self.assertEqual(MultisetVariant.from_name(str(variant)), variant)
        self.assertEqual(str(MultisetVariant.SORTED), "sorted")
        self.assertEqual(repr(MultisetVariant.SYMMETRIZED), "MultisetVariant.SYMMETRIZED")

    def test_unknown_name(self):
        """An unknown name raises."""
        with self.assertRaises(ValueError):
            MultisetVariant.from_name("ascending")

    def test_pickle(self):
        """A variant survives pickling."""
        for variant in (MultisetVariant.SORTED, MultisetVariant.SYMMETRIZED):
            with self.subTest(variant=variant):
                self.assertEqual(pickle.loads(pickle.dumps(variant)), variant)


class TestMultisetSpec(unittest.TestCase):
    """Tests for the multiset spec."""

    def test_widths(self):
        """The slot width is the number of bits of the number of modes."""
        for num_modes, width in [(1, 1), (2, 2), (3, 2), (4, 3), (7, 3), (8, 4), (64, 7)]:
            with self.subTest(num_modes=num_modes):
                spec = MultisetSpec(3, "sorted", num_modes=num_modes)
                self.assertEqual(spec.slot_width, width)
                self.assertEqual(spec.total_width, 3 * width)

    def test_variant_argument(self):
        """The variant is given by enum or by name."""
        self.assertEqual(
            MultisetSpec(2, MultisetVariant.SYMMETRIZED), MultisetSpec(2, "symmetrized")
        )
        self.assertEqual(MultisetSpec(2, "sorted").variant, MultisetVariant.SORTED)
        with self.assertRaises(ValueError):
            MultisetSpec(2, "ascending")
        with self.assertRaises(TypeError):
            MultisetSpec(2, 0)

    def test_variant_required(self):
        """There is no default variant."""
        with self.assertRaises(TypeError):
            MultisetSpec(2)  # type: ignore[call-arg]

    def test_invalid(self):
        """Zero slots or zero modes raise."""
        with self.assertRaises(ValueError):
            MultisetSpec(0, "sorted")
        with self.assertRaises(ValueError):
            MultisetSpec(2, "sorted", num_modes=0)

    def test_open_modes(self):
        """An open spec raises where the slot width is needed, until it is resolved."""
        spec = MultisetSpec(4, "sorted")
        self.assertIsNone(spec.num_modes)
        with self.assertRaises(ValueError):
            _ = spec.slot_width
        with self.assertRaises(ValueError):
            spec.occupations_to_bitstring([1, 0])
        resolved = spec.resolve(64)
        self.assertEqual(resolved.num_modes, 64)
        self.assertEqual(resolved.total_width, 28)
        self.assertEqual(resolved, MultisetSpec(4, "sorted", num_modes=64))

    def test_resolve_fixed(self):
        """A fixed spec resolves only to its own number of modes."""
        spec = MultisetSpec(2, "sorted", num_modes=3)
        self.assertEqual(spec.resolve(3), spec)
        with self.assertRaises(ValueError):
            spec.resolve(4)

    def test_documented_example(self):
        """The example of the docs: two bosons in mode 1 and one in mode 3."""
        spec = MultisetSpec(4, "sorted", num_modes=4)
        self.assertEqual(spec.occupations_to_bitstring([0, 2, 0, 1]), "000100010010")
        self.assertEqual(spec.bitstring_to_occupations("000100010010"), [0, 2, 0, 1])

    def test_vacuum(self):
        """The vacuum is the all-zero register."""
        for num_modes, max_total in itertools.product((1, 2, 3), (1, 2, 3)):
            with self.subTest(num_modes=num_modes, max_total=max_total):
                spec = MultisetSpec(max_total, "sorted", num_modes=num_modes)
                vacuum = [0] * num_modes
                self.assertEqual(spec.occupations_to_bitstring(vacuum), "0" * spec.total_width)
                self.assertEqual(spec.bitstring_to_occupations("0" * spec.total_width), vacuum)

    def test_round_trip(self):
        """Every Fock state within the truncation round-trips, matching the conventions."""
        for num_modes, max_total in itertools.product((1, 2, 3), (1, 2, 3)):
            spec = MultisetSpec(max_total, "sorted", num_modes=num_modes)
            seen = set()
            for occupations in itertools.product(range(max_total + 1), repeat=num_modes):
                if sum(occupations) > max_total:
                    continue
                with self.subTest(spec=spec, occupations=occupations):
                    bitstring = spec.occupations_to_bitstring(list(occupations))
                    self.assertEqual(bitstring, expected_bitstring(list(occupations), max_total))
                    self.assertEqual(spec.bitstring_to_occupations(bitstring), list(occupations))
                    seen.add(bitstring)
            # one bitstring per state
            count = sum(
                1
                for occupations in itertools.product(range(max_total + 1), repeat=num_modes)
                if sum(occupations) <= max_total
            )
            self.assertEqual(len(seen), count)

    def test_sorted_rejects_unsorted(self):
        """Under the sorted variant, only the sorted ordering of the labels is a state."""
        spec = MultisetSpec(2, "sorted", num_modes=3)
        # slot 0 holds label 2, slot 1 holds label 1
        with self.assertRaises(ValueError):
            spec.bitstring_to_occupations("0110")
        # an empty slot before an occupied one
        with self.assertRaises(ValueError):
            spec.bitstring_to_occupations("0100")

    def test_symmetrized_counts(self):
        """Under the symmetrized variant, every ordering of the labels is the same state."""
        spec = MultisetSpec(2, "symmetrized", num_modes=3)
        self.assertEqual(spec.bitstring_to_occupations("0110"), [1, 1, 0])
        self.assertEqual(spec.bitstring_to_occupations("1001"), [1, 1, 0])
        self.assertEqual(spec.bitstring_to_occupations("0100"), [1, 0, 0])
        with self.assertRaises(ValueError):
            spec.occupations_to_bitstring([1, 1, 0])

    def test_invalid_bitstrings(self):
        """Bitstrings of the wrong length, with other characters or beyond the last mode raise."""
        spec = MultisetSpec(2, "sorted", num_modes=3)
        for bitstring in ("000", "00000", "00a0"):
            with self.subTest(bitstring=bitstring), self.assertRaises(ValueError):
                spec.bitstring_to_occupations(bitstring)
        # two modes also take two qubits per slot, which leaves the label 3 unused
        spec = MultisetSpec(2, "sorted", num_modes=2)
        with self.assertRaises(ValueError):
            spec.bitstring_to_occupations("0011")

    def test_invalid_occupations(self):
        """Occupations of the wrong length or beyond the truncation raise."""
        spec = MultisetSpec(2, "sorted", num_modes=3)
        with self.assertRaises(ValueError):
            spec.occupations_to_bitstring([1, 0])
        with self.assertRaises(ValueError):
            spec.occupations_to_bitstring([1, 1, 1])

    def test_repr(self):
        """The repr names the variant and the number of modes, if fixed."""
        self.assertEqual(repr(MultisetSpec(4, "sorted")), "MultisetSpec(4, MultisetVariant.SORTED)")
        self.assertEqual(
            repr(MultisetSpec(2, "symmetrized", num_modes=3)),
            "MultisetSpec(2, MultisetVariant.SYMMETRIZED, num_modes=3)",
        )

    def test_equality_and_hash(self):
        """Equal specs are equal and hash alike."""
        self.assertEqual(MultisetSpec(2, "sorted", num_modes=3), MultisetSpec(2, "sorted", 3))
        self.assertNotEqual(MultisetSpec(2, "sorted"), MultisetSpec(2, "symmetrized"))
        self.assertNotEqual(MultisetSpec(2, "sorted"), MultisetSpec(2, "sorted", num_modes=3))
        self.assertEqual(
            len({MultisetSpec(2, "sorted", 3), MultisetSpec(2, "sorted", num_modes=3)}), 1
        )

    def test_pickle(self):
        """A spec survives pickling."""
        for spec in (MultisetSpec(4, "sorted"), MultisetSpec(2, "symmetrized", num_modes=3)):
            with self.subTest(spec=spec):
                self.assertEqual(pickle.loads(pickle.dumps(spec)), spec)
