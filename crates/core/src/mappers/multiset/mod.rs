// This code is a Qiskit project.
//
// (C) Copyright IBM 2026.
//
// This code is licensed under the Apache License, Version 2.0. You may
// obtain a copy of this license in the LICENSE.txt file in the root directory
// of this source tree or at https://www.apache.org/licenses/LICENSE-2.0.
//
// Any modifications or derivative works of this code must retain this
// copyright notice, and modified files need to carry a notice indicating
// that they have been altered from the originals.

//! The multiset encoding of a register of bosonic modes.
//!
//! The occupation encodings of [`levels`](crate::mappers::levels) truncate every mode on its own,
//! so a register of `N` modes costs qubits linear in `N`. The multiset encoding truncates the
//! *total* boson number instead. A Fock state with at most `p` bosons is the multiset of its
//! occupied modes, `|0, 2, 0, 1>` being `{1, 1, 3}`, and that multiset is stored in `p` *slots*,
//! each holding the label of one boson. That costs `p * w` qubits, with the slot width
//! `w = ceil(log2(N + 1))`, which is logarithmic in `N`.
//!
//! # Conventions
//!
//! These are fixed here and nowhere else; see [`spec`] for the code that implements them.
//!
//! - Mode `i` is stored as the label `i + 1`, and the label [`spec::EMPTY_LABEL`] (`0`) marks an
//!   empty slot. A state with fewer than `p` bosons therefore leaves slots empty, and the vacuum
//!   leaves all of them empty, so the all-zero register is the vacuum, as it is for the compact
//!   occupation encodings. Each slot needs `N + 1` values, hence the `+ 1` in the slot width.
//! - Within a slot the label is stored in standard binary, little-endian: bit `q` of the label is
//!   qubit `q` of the slot, as for every [`LevelEncoding`](crate::mappers::levels::encoding).
//! - Slot `k` occupies the qubits `k * w .. (k + 1) * w`, so slot 0 sits on the lowest qubits. A
//!   register wider than `p * w` leaves its surplus qubits idle at the end.
//!
//! # Variants
//!
//! The two [`spec::MultisetVariant`]s share the layout and the labels and differ in which states
//! of the slots stand for a Fock state.
//!
//! - **Sorted.** The labels are kept in ascending order with the empty slots last, that is the
//!   label `0` sorts as if it were larger than every mode label. Each Fock state is then exactly
//!   one bitstring, `{1, 1, 3}` with `p = 4` being the labels `(2, 2, 4, 0)`.
//! - **Symmetrized.** A Fock state is the normalized symmetric superposition of all orderings of
//!   its labels over the slots, as in first quantization. The empty label is reserved here too, so
//!   states with fewer than `p` bosons are allowed and the layout is that of the sorted variant.

pub mod spec;
