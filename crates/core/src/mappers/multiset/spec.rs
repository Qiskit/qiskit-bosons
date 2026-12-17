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

//! The truncation and variant of a multiset-encoded register, and the layout of its slots.
//!
//! A [`MultisetSpec`] is the one place that knows how many slots a register has and how the
//! labels are laid out on qubits, just as a [`LevelSpec`](crate::mappers::levels::spec::LevelSpec)
//! is for the occupation encodings. Applied to a definite number of modes it gives a
//! [`SlotLayout`], from which every consumer derives the qubits of a slot and the bit pattern of a
//! state. See the [module documentation](super) for the conventions.

use std::cmp::Ordering;
use thiserror::Error;

/// The label of an empty slot.
///
/// Mode `i` is stored as the label `i + 1`, so `0` is free to mean "no boson in this slot", and
/// the all-zero register is the vacuum.
pub const EMPTY_LABEL: u32 = 0;

/// The largest number of modes a register can have, so that the label `num_modes` of the last mode
/// fits a `u32`.
const MAX_NUM_MODES: u32 = u32::MAX - 1;

/// The ways in which building or applying a [`MultisetSpec`] can fail.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum MultisetSpecError {
    #[error("max_total = 0 leaves no slot; at least one boson must fit the register")]
    NoSlots,
    #[error("num_modes = 0 leaves no mode to store; a register needs at least one mode")]
    NoModes,
    #[error("num_modes = {0} is too large; it must not exceed {MAX_NUM_MODES}")]
    TooManyModes(u32),
    #[error("the spec covers {expected} modes, but {got} were expected")]
    ModeCountMismatch { expected: u32, got: u32 },
    #[error("the operator acts on {needed} modes, but the spec covers only {available}")]
    TooFewModes { needed: u32, available: u32 },
    #[error("{num_qubits} qubits are too few: the spec needs at least {needed}")]
    NumQubitsTooSmall { num_qubits: u32, needed: u32 },
    #[error("the register would need more than u32::MAX qubits")]
    TooManyQubits,
    #[error("the state holds {total} bosons, but the register has only {max_total} slots")]
    TooManyBosons { total: u64, max_total: u32 },
    #[error(
        "slot {slot} holds the label {label}, but the {num_modes} modes use only the labels \
         1..={num_modes} (and 0 for an empty slot)"
    )]
    InvalidLabel {
        slot: usize,
        label: u32,
        num_modes: u32,
    },
    #[error(
        "slot {slot} breaks the order of the sorted variant, which keeps the labels ascending \
         with the empty slots last"
    )]
    Unsorted { slot: usize },
    #[error("expected {expected} bits, one per qubit of the register, but got {got}")]
    BitCountMismatch { expected: usize, got: usize },
    #[error("expected {expected} labels, one per slot, but got {got}")]
    SlotCountMismatch { expected: usize, got: usize },
    #[error(
        "the symmetrized variant maps only operators that conserve the boson number; the sorted \
         variant also maps number-changing ones"
    )]
    NotNumberConserving,
    #[error(
        "the symmetrized variant maps only operators in normal order, with every creation operator \
         to the left of every annihilation operator; bring the operator into that form with \
         normal_ordered() first"
    )]
    NotNormalOrdered,
}

/// How the labels of a Fock state are arranged on the slots.
///
/// See the [module documentation](super) for the two variants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MultisetVariant {
    /// The labels in ascending order, with the empty slots last: one bitstring per Fock state.
    Sorted,
    /// The symmetric superposition of all orderings of the labels over the slots.
    Symmetrized,
}

/// The truncation of a register to at most `max_total` bosons, its variant, and optionally its
/// number of modes.
///
/// The number of modes may be left open, in which case it is fixed by whatever the spec is applied
/// to, as for a uniform [`LevelSpec`](crate::mappers::levels::spec::LevelSpec). It decides the slot
/// width, so a spec applied to a register must be applied with the size of that register.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct MultisetSpec {
    max_total: u32,
    variant: MultisetVariant,
    num_modes: Option<u32>,
}

/// A [`MultisetSpec`] applied to a definite number of modes.
///
/// Slot `k` occupies the qubits `k * slot_width .. (k + 1) * slot_width`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SlotLayout {
    /// The number of modes, whose labels are `1..=num_modes`.
    pub num_modes: u32,
    /// The number of slots, which is the largest number of bosons the register holds.
    pub num_slots: u32,
    /// The number of qubits of one slot, `ceil(log2(num_modes + 1))`.
    pub slot_width: u32,
    /// The number of qubits all slots together occupy.
    pub total_width: u32,
}

impl MultisetSpec {
    /// Builds a spec for at most `max_total` bosons.
    ///
    /// Fails if `max_total` is zero, or if `num_modes` is given and is zero or too large.
    pub fn new(
        max_total: u32,
        variant: MultisetVariant,
        num_modes: Option<u32>,
    ) -> Result<Self, MultisetSpecError> {
        if max_total == 0 {
            return Err(MultisetSpecError::NoSlots);
        }
        if let Some(num_modes) = num_modes {
            check_num_modes(num_modes)?;
            // fail early if the register would not fit, rather than when the spec is applied
            SlotLayout::new(num_modes, max_total)?;
        }
        Ok(Self {
            max_total,
            variant,
            num_modes,
        })
    }

    /// Returns the largest number of bosons the register holds, which is its number of slots.
    pub fn max_total(&self) -> u32 {
        self.max_total
    }

    /// Returns how the labels of a Fock state are arranged on the slots.
    pub fn variant(&self) -> MultisetVariant {
        self.variant
    }

    /// Returns the number of modes the spec covers, or `None` if it leaves that open.
    pub fn num_modes(&self) -> Option<u32> {
        self.num_modes
    }

    /// Returns this spec with its number of modes fixed to `num_modes`.
    ///
    /// A spec that already covers a number of modes must cover exactly that many.
    pub fn resolve(&self, num_modes: u32) -> Result<Self, MultisetSpecError> {
        if let Some(expected) = self.num_modes
            && expected != num_modes
        {
            return Err(MultisetSpecError::ModeCountMismatch {
                expected,
                got: num_modes,
            });
        }
        Self::new(self.max_total, self.variant, Some(num_modes))
    }

    /// Returns the layout of the spec's own number of modes, or `None` if it leaves that open.
    pub fn fixed_layout(&self) -> Option<SlotLayout> {
        self.num_modes.map(|num_modes| {
            SlotLayout::new(num_modes, self.max_total)
                .expect("the layout of a fixed number of modes is checked when the spec is built")
        })
    }

    /// Applies the spec to an operator acting on `min_num_modes` modes, as a mapper needs it.
    ///
    /// A spec that covers a number of modes must cover at least `min_num_modes` and keeps all of
    /// its own. A spec that leaves the number of modes open is applied to exactly `min_num_modes`,
    /// which may then be zero (an operator acting on no mode, whose slots have width zero). With
    /// `num_qubits` given, the register may be wider than the slots need, in which case the surplus
    /// qubits are idle and sit at the end. Returns the layout and the register width.
    pub fn mapping_layout(
        &self,
        min_num_modes: u32,
        num_qubits: Option<u32>,
    ) -> Result<(SlotLayout, u32), MultisetSpecError> {
        let layout = match self.num_modes {
            Some(available) => {
                if min_num_modes > available {
                    return Err(MultisetSpecError::TooFewModes {
                        needed: min_num_modes,
                        available,
                    });
                }
                SlotLayout::new(available, self.max_total)?
            }
            None => {
                if min_num_modes > MAX_NUM_MODES {
                    return Err(MultisetSpecError::TooManyModes(min_num_modes));
                }
                SlotLayout::new(min_num_modes, self.max_total)?
            }
        };
        let num_qubits = match num_qubits {
            None => layout.total_width,
            Some(num_qubits) if num_qubits >= layout.total_width => num_qubits,
            Some(num_qubits) => {
                return Err(MultisetSpecError::NumQubitsTooSmall {
                    num_qubits,
                    needed: layout.total_width,
                });
            }
        };
        Ok((layout, num_qubits))
    }
}

impl SlotLayout {
    /// Builds the layout of `num_slots` slots for `num_modes` modes.
    fn new(num_modes: u32, num_slots: u32) -> Result<Self, MultisetSpecError> {
        let slot_width = slot_width(num_modes);
        let total_width = num_slots
            .checked_mul(slot_width)
            .ok_or(MultisetSpecError::TooManyQubits)?;
        Ok(Self {
            num_modes,
            num_slots,
            slot_width,
            total_width,
        })
    }

    /// Returns the index of the first qubit of slot `slot`.
    pub fn slot_offset(&self, slot: u32) -> u32 {
        slot * self.slot_width
    }

    /// Returns the labels of the sorted variant for a Fock state given by its occupations.
    ///
    /// `occupations[i]` is the number of bosons in mode `i`, with one entry per mode. The result has
    /// one label per slot: every boson as the label of its mode, ascending, padded with empty slots.
    pub fn sorted_labels(&self, occupations: &[u32]) -> Result<Vec<u32>, MultisetSpecError> {
        if occupations.len() != self.num_modes as usize {
            return Err(MultisetSpecError::ModeCountMismatch {
                expected: self.num_modes,
                got: occupations.len() as u32,
            });
        }
        let total: u64 = occupations.iter().map(|&n| u64::from(n)).sum();
        if total > u64::from(self.num_slots) {
            return Err(MultisetSpecError::TooManyBosons {
                total,
                max_total: self.num_slots,
            });
        }
        let mut labels = Vec::with_capacity(self.num_slots as usize);
        // modes in ascending order give ascending labels
        for (mode, &occupation) in occupations.iter().enumerate() {
            labels.extend(std::iter::repeat_n(
                mode_label(mode as u32),
                occupation as usize,
            ));
        }
        labels.resize(self.num_slots as usize, EMPTY_LABEL);
        Ok(labels)
    }

    /// Returns the occupations of the Fock state that the slots hold.
    ///
    /// Every label must belong to a mode or mark an empty slot. Under [`MultisetVariant::Sorted`]
    /// the labels must also be in the sorted order, since no other arrangement stands for a state.
    /// Under [`MultisetVariant::Symmetrized`] any arrangement is one component of the superposition
    /// of its state, so the labels are only counted.
    pub fn occupations(
        &self,
        labels: &[u32],
        variant: MultisetVariant,
    ) -> Result<Vec<u32>, MultisetSpecError> {
        if labels.len() != self.num_slots as usize {
            return Err(MultisetSpecError::SlotCountMismatch {
                expected: self.num_slots as usize,
                got: labels.len(),
            });
        }
        let mut occupations = vec![0u32; self.num_modes as usize];
        for (slot, &label) in labels.iter().enumerate() {
            if label > self.num_modes {
                return Err(MultisetSpecError::InvalidLabel {
                    slot,
                    label,
                    num_modes: self.num_modes,
                });
            }
            if variant == MultisetVariant::Sorted
                && slot > 0
                && compare_labels(labels[slot - 1], label) == Ordering::Greater
            {
                return Err(MultisetSpecError::Unsorted { slot });
            }
            if let Some(mode) = label_mode(label) {
                occupations[mode as usize] += 1;
            }
        }
        Ok(occupations)
    }

    /// Returns the bits of the qubits that hold the given labels, one per qubit of the slots.
    ///
    /// Bit `k * slot_width + q` is bit `q` of the label of slot `k`.
    ///
    /// # Panics
    ///
    /// Panics if there is not one label per slot.
    pub fn labels_to_bits(&self, labels: &[u32]) -> Vec<bool> {
        assert_eq!(labels.len(), self.num_slots as usize);
        labels
            .iter()
            .flat_map(|&label| (0..self.slot_width).map(move |q| (label >> q) & 1 == 1))
            .collect()
    }

    /// Returns the label of every slot from the bits of the qubits of the slots.
    ///
    /// The inverse of [`Self::labels_to_bits`]. The labels are not checked; see
    /// [`Self::occupations`].
    pub fn bits_to_labels(&self, bits: &[bool]) -> Result<Vec<u32>, MultisetSpecError> {
        if bits.len() != self.total_width as usize {
            return Err(MultisetSpecError::BitCountMismatch {
                expected: self.total_width as usize,
                got: bits.len(),
            });
        }
        if self.slot_width == 0 {
            return Ok(vec![EMPTY_LABEL; self.num_slots as usize]);
        }
        Ok(bits
            .chunks(self.slot_width as usize)
            .map(|slot| {
                slot.iter()
                    .enumerate()
                    .fold(0u32, |label, (q, &bit)| label | (u32::from(bit) << q))
            })
            .collect())
    }
}

/// Returns the label that stores mode `mode`.
pub fn mode_label(mode: u32) -> u32 {
    mode + 1
}

/// Returns the mode a label stores, or `None` for the empty label.
pub fn label_mode(label: u32) -> Option<u32> {
    label.checked_sub(1)
}

/// Compares two labels in the order of the sorted variant: ascending, with the empty label last.
fn compare_labels(a: u32, b: u32) -> Ordering {
    (a == EMPTY_LABEL, a).cmp(&(b == EMPTY_LABEL, b))
}

/// Returns the number of qubits one slot needs to tell the `num_modes + 1` labels apart.
fn slot_width(num_modes: u32) -> u32 {
    u32::BITS - num_modes.leading_zeros()
}

fn check_num_modes(num_modes: u32) -> Result<(), MultisetSpecError> {
    if num_modes == 0 {
        return Err(MultisetSpecError::NoModes);
    }
    if num_modes > MAX_NUM_MODES {
        return Err(MultisetSpecError::TooManyModes(num_modes));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const SORTED: MultisetVariant = MultisetVariant::Sorted;
    const SYMMETRIZED: MultisetVariant = MultisetVariant::Symmetrized;

    /// The slot width is the bit length of the largest label, `ceil(log2(num_modes + 1))`.
    #[test]
    fn test_slot_width() {
        let widths: Vec<u32> = [1, 2, 3, 4, 7, 8, 64].map(slot_width).to_vec();
        assert_eq!(widths, vec![1, 2, 2, 3, 3, 4, 7]);
        assert_eq!(slot_width(0), 0);
        assert_eq!(slot_width(MAX_NUM_MODES), 32);
    }

    #[test]
    fn test_layout() {
        let spec = MultisetSpec::new(4, SORTED, Some(4)).unwrap();
        let layout = spec.fixed_layout().unwrap();
        assert_eq!(
            layout,
            SlotLayout {
                num_modes: 4,
                num_slots: 4,
                slot_width: 3,
                total_width: 12
            }
        );
        assert_eq!(
            (0..4)
                .map(|slot| layout.slot_offset(slot))
                .collect::<Vec<_>>(),
            vec![0, 3, 6, 9]
        );
    }

    #[test]
    fn test_labels() {
        assert_eq!(mode_label(0), 1);
        assert_eq!(label_mode(1), Some(0));
        assert_eq!(label_mode(EMPTY_LABEL), None);
        // ascending, with the empty label last
        let mut labels = vec![0, 3, 1, 0, 2];
        labels.sort_by(|&a, &b| compare_labels(a, b));
        assert_eq!(labels, vec![1, 2, 3, 0, 0]);
    }

    /// The example of the module documentation, with the bits of every slot spelled out.
    #[test]
    fn test_example_state() {
        let layout = MultisetSpec::new(4, SORTED, Some(4))
            .unwrap()
            .fixed_layout()
            .unwrap();
        let labels = layout.sorted_labels(&[0, 2, 0, 1]).unwrap();
        assert_eq!(labels, vec![2, 2, 4, 0]);
        let bits = layout.labels_to_bits(&labels);
        let expected: Vec<bool> = [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0]
            .map(|bit| bit == 1)
            .to_vec();
        assert_eq!(bits, expected);
        assert_eq!(layout.bits_to_labels(&bits).unwrap(), labels);
        assert_eq!(
            layout.occupations(&labels, SORTED).unwrap(),
            vec![0, 2, 0, 1]
        );
    }

    #[test]
    fn test_vacuum_is_all_zero() {
        let layout = MultisetSpec::new(3, SORTED, Some(5))
            .unwrap()
            .fixed_layout()
            .unwrap();
        let labels = layout.sorted_labels(&[0; 5]).unwrap();
        assert_eq!(labels, vec![EMPTY_LABEL; 3]);
        assert!(layout.labels_to_bits(&labels).iter().all(|&bit| !bit));
    }

    /// Every Fock state within the truncation round-trips, and distinct states get distinct bits.
    #[test]
    fn test_round_trip_is_a_bijection() {
        let layout = MultisetSpec::new(3, SORTED, Some(3))
            .unwrap()
            .fixed_layout()
            .unwrap();
        let mut seen = std::collections::HashSet::new();
        for a in 0..=3u32 {
            for b in 0..=3 - a {
                for c in 0..=3 - a - b {
                    let occupations = vec![a, b, c];
                    let labels = layout.sorted_labels(&occupations).unwrap();
                    let bits = layout.labels_to_bits(&labels);
                    assert!(seen.insert(bits.clone()));
                    let back = layout.bits_to_labels(&bits).unwrap();
                    assert_eq!(layout.occupations(&back, SORTED).unwrap(), occupations);
                }
            }
        }
        // C(3 + 3, 3) states of at most three bosons in three modes
        assert_eq!(seen.len(), 20);
    }

    #[test]
    fn test_sorted_rejects_other_arrangements() {
        let layout = MultisetSpec::new(3, SORTED, Some(3))
            .unwrap()
            .fixed_layout()
            .unwrap();
        // descending labels
        assert_eq!(
            layout.occupations(&[2, 1, 0], SORTED).unwrap_err(),
            MultisetSpecError::Unsorted { slot: 1 }
        );
        // an empty slot before an occupied one
        assert_eq!(
            layout.occupations(&[1, 0, 2], SORTED).unwrap_err(),
            MultisetSpecError::Unsorted { slot: 2 }
        );
        // a label beyond the last mode
        assert_eq!(
            layout.occupations(&[1, 2, 4], SORTED).unwrap_err(),
            MultisetSpecError::InvalidLabel {
                slot: 2,
                label: 4,
                num_modes: 3
            }
        );
    }

    /// Under the symmetrized variant every arrangement of the labels counts the same state.
    #[test]
    fn test_symmetrized_counts_any_arrangement() {
        let layout = MultisetSpec::new(3, SYMMETRIZED, Some(3))
            .unwrap()
            .fixed_layout()
            .unwrap();
        for labels in [[2, 1, 0], [1, 0, 2], [0, 2, 1]] {
            assert_eq!(
                layout.occupations(&labels, SYMMETRIZED).unwrap(),
                vec![1, 1, 0]
            );
        }
        assert!(matches!(
            layout.occupations(&[0, 0, 4], SYMMETRIZED),
            Err(MultisetSpecError::InvalidLabel { .. })
        ));
    }

    #[test]
    fn test_sorted_labels_checks_the_state() {
        let layout = MultisetSpec::new(2, SORTED, Some(3))
            .unwrap()
            .fixed_layout()
            .unwrap();
        assert_eq!(
            layout.sorted_labels(&[1, 1, 1]).unwrap_err(),
            MultisetSpecError::TooManyBosons {
                total: 3,
                max_total: 2
            }
        );
        assert_eq!(
            layout.sorted_labels(&[1, 1]).unwrap_err(),
            MultisetSpecError::ModeCountMismatch {
                expected: 3,
                got: 2
            }
        );
        assert_eq!(
            layout.bits_to_labels(&[false; 5]).unwrap_err(),
            MultisetSpecError::BitCountMismatch {
                expected: 4,
                got: 5
            }
        );
    }

    #[test]
    fn test_invalid_specs_are_rejected() {
        assert_eq!(
            MultisetSpec::new(0, SORTED, None).unwrap_err(),
            MultisetSpecError::NoSlots
        );
        assert_eq!(
            MultisetSpec::new(2, SORTED, Some(0)).unwrap_err(),
            MultisetSpecError::NoModes
        );
        assert_eq!(
            MultisetSpec::new(2, SORTED, Some(u32::MAX)).unwrap_err(),
            MultisetSpecError::TooManyModes(u32::MAX)
        );
        assert_eq!(
            MultisetSpec::new(u32::MAX, SORTED, Some(4)).unwrap_err(),
            MultisetSpecError::TooManyQubits
        );
    }

    #[test]
    fn test_resolve() {
        let open = MultisetSpec::new(2, SYMMETRIZED, None).unwrap();
        assert_eq!(open.num_modes(), None);
        assert_eq!(open.fixed_layout(), None);
        let resolved = open.resolve(5).unwrap();
        assert_eq!(resolved.num_modes(), Some(5));
        assert_eq!(resolved.variant(), SYMMETRIZED);
        assert_eq!(resolved.fixed_layout().unwrap().total_width, 6);
        assert_eq!(
            resolved.resolve(4).unwrap_err(),
            MultisetSpecError::ModeCountMismatch {
                expected: 5,
                got: 4
            }
        );
        assert_eq!(open.resolve(0).unwrap_err(), MultisetSpecError::NoModes);
    }

    #[test]
    fn test_mapping_layout_pads_and_checks() {
        let open = MultisetSpec::new(2, SORTED, None).unwrap();
        // the open spec follows the operator
        let (layout, num_qubits) = open.mapping_layout(3, None).unwrap();
        assert_eq!((layout.slot_width, num_qubits), (2, 4));
        let (layout, num_qubits) = open.mapping_layout(4, Some(9)).unwrap();
        assert_eq!((layout.slot_width, num_qubits), (3, 9));
        assert_eq!(
            open.mapping_layout(4, Some(5)).unwrap_err(),
            MultisetSpecError::NumQubitsTooSmall {
                num_qubits: 5,
                needed: 6
            }
        );
        // an operator on no mode needs no qubit
        assert_eq!(open.mapping_layout(0, None).unwrap().1, 0);

        // a fixed spec keeps its own modes, which decide the slot width
        let fixed = MultisetSpec::new(2, SORTED, Some(4)).unwrap();
        let (layout, num_qubits) = fixed.mapping_layout(1, None).unwrap();
        assert_eq!((layout.num_modes, layout.slot_width, num_qubits), (4, 3, 6));
        assert_eq!(
            fixed.mapping_layout(5, None).unwrap_err(),
            MultisetSpecError::TooFewModes {
                needed: 5,
                available: 4
            }
        );
    }
}
