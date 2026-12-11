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

//! The multiset boson-to-qubit mapping.
//!
//! A [`MultisetSpec`] truncates the *total* boson number to `p` and stores a Fock state as the
//! labels of its bosons' modes, one per slot; see the [module documentation of the
//! spec](crate::mappers::multiset) for the conventions.
//!
//! # The sorted variant
//!
//! Under [`MultisetVariant::Sorted`] every Fock state within the truncation is one bitstring: the
//! labels of its bosons in ascending order. A product of ladder operators maps a Fock state to a
//! multiple of one other Fock state, or to zero, so a term is described completely by its
//! *transitions*: for every state `m` it does not annihilate, the state `n(m)` it maps to and the
//! amplitude. The term maps to the sum of `amplitude * |n(m)><m|` over them.
//!
//! For example, take `N = 2` modes, `p = 2` slots and the hop `b†_1 b_0`, which moves a boson from
//! mode 0 to mode 1. It annihilates every state without a boson in mode 0, which leaves three
//! transitions (mode `i` is label `i + 1`, and 0 is an empty slot):
//!
//! ```text
//! from           labels    to             labels    amplitude
//! |1,0>          [1, 0]    |0,1>          [2, 0]    1
//! |1,1>          [1, 2]    |0,2>          [2, 2]    sqrt(2)
//! |2,0>          [1, 1]    |1,1>          [1, 2]    sqrt(2)
//! ```
//!
//! Each `|n><m|` is a product over the slots, so it is encoded one slot at a time through
//! [`encode_matrix_element`], like a matrix element of a single system: in the last row, slot 0
//! keeps the label 1 (a projector) and slot 1 changes from the label 1 to 2 (a transfer).
//! [`compose_disjoint`] multiplies the slots together. A bitstring that is not a state never
//! appears in a transition, so the result is exactly zero on it, and the code space is kept.
//!
//! ## Which states a term acts on
//!
//! The transitions are found without trying every state. One pass over the term, in the order its
//! ladder operators act, gives two numbers:
//!
//! - `need`, per mode: the most bosons the annihilators take out of it before creators return
//!   them. In a state with fewer, an annihilator finds the mode empty, and the state is
//!   annihilated. `b†_1 b_0` needs one boson in mode 0, `b_0 b_0` two, and `b_0 b†_0 b_0` only one,
//!   since its creator returns the boson before the second annihilator takes it.
//! - `rise`: how far the boson number climbs above its starting value along the way. The product
//!   is truncated **step by step**, as [`single_mode_matrix`] does for one mode: a creator applied
//!   to a state that already holds `p` bosons leaves the truncation and gives zero. A state of `T`
//!   bosons therefore survives only if `T + rise <= p`.
//!
//! The states a term acts on are `need` plus every way of adding at most
//! `budget = p - sum(need) - rise` bosons on top. For `b†_1 b_0`, `need = (1, 0)`, `rise = 0` and
//! `budget = 1`, which gives the three states above.
//!
//! The step-by-step truncation makes a term differ from the untruncated one only where its boson
//! number rises above `p` along the way. A term in normal order first lowers the boson number and
//! then raises it, so it never rises above the larger of the two states it connects, and it maps
//! exactly between every pair of states within the truncation. A term in any other order can rise
//! above both: `b_0 b†_0` has `rise = 1`, so it gives zero on the top sector instead of `n + 1`.
//!
//! # The symmetrized variant
//!
//! Under [`MultisetVariant::Symmetrized`] a Fock state with `T` bosons is the symmetric
//! superposition of all orderings of its `T` labels and `p - T` empty labels over the slots. This
//! is first quantization: the slots are `p` particles, each in one of `N + 1` single-particle
//! states, and the empty label is one more of them, which holds the bosons that are not in any
//! mode. On the symmetric subspace a normal-ordered, number-conserving term
//! `b†_{c_1} .. b†_{c_r} b_{a_1} .. b_{a_r}` is
//!
//! ```text
//! sum over distinct slots k_1, .., k_r of  prod_t |c_t + 1><a_t + 1|_{k_t}
//! ```
//!
//! the familiar first-quantized form of an `r`-body operator. Which creator is paired with which
//! annihilator does not matter on that subspace, since the annihilators commute. The empty label is
//! never touched, so it acts as a reservoir: the total of all `N + 1` single-particle states stays
//! `p`, and the term maps exactly on every sector of up to `p` bosons, without any truncation defect.
//!
//! The sum is the first-quantized form of a term in normal order only: read as written, `b_0 b†_0`
//! would give `b†_0 b_0`, without the `+ 1`. So an operator that is not in normal order is
//! refused rather than reordered, and the caller normal-orders it. A term that changes the boson
//! number is refused too: it would have to move a particle out of or into the reservoir, which no
//! sum over slots of the form above does. The mapped operator is defined on the symmetric subspace
//! only; outside it, it is whatever the sum above happens to be.
//!
//! [`single_mode_matrix`]: crate::mappers::library::occupation::single_mode_matrix

use crate::mappers::levels::encoding::LevelBits;
use crate::mappers::levels::matrix::{
    EncodedTerm, compose_disjoint, encode_matrix_element, encoded_sum,
};
use crate::mappers::multiset::spec::{
    MultisetSpec, MultisetSpecError, MultisetVariant, SlotLayout, mode_label,
};
use crate::mappers::qk_obs::{ffi_backend as ffi, map_operator, qk_coeff};
use crate::operators::OperatorTrait;
use crate::operators::boson_operator::BosonOperator;
use num_complex::Complex64;

/// The largest number of transitions handed to [`map_operator`] as one item.
///
/// A sorted term has one transition per state it does not annihilate, which can be every state of
/// the truncation. Mapping the transitions in chunks bounds the observable that one item builds
/// before it is merged, and lets the threads share the work of a single term.
const TRANSITIONS_PER_CHUNK: usize = 256;

/// One matrix element `<row| O |col>` between two states of the register, given by their labels.
struct Transition {
    /// The label of every slot of the state the term maps to.
    row: Vec<u32>,
    /// The label of every slot of the state the term maps from.
    col: Vec<u32>,
    /// The matrix element, the product of the square roots the ladder operators contribute.
    amplitude: f64,
}

/// Maps a [`BosonOperator`] onto a Qiskit `SparseObservable` under the multiset encoding.
///
/// The slots are laid out as the spec assigns them. A spec that leaves the number of modes open is
/// applied to the `op.min_num_modes()` modes the operator needs; one that fixes it keeps all of its
/// own modes and must cover at least that many. The register has `num_qubits` qubits if given, which
/// may exceed what the slots need (the surplus qubits are idle and sit at the end), and is exactly
/// as wide as the slots otherwise.
///
/// # Errors
///
/// Returns a [`MultisetSpecError`] if `op` acts on more modes than a fixed `spec` covers, if
/// `num_qubits` is smaller than the register the slots need, or if the spec uses the symmetrized
/// variant and `op` is not in normal order or does not conserve the boson number.
pub fn boson_multiset_encoding(
    op: &BosonOperator,
    spec: &MultisetSpec,
    num_qubits: Option<u32>,
) -> Result<*mut ffi::QkObs, MultisetSpecError> {
    // This also guards against out-of-range indices, which would otherwise reach `qk_obs_*` and
    // abort the process with a non-unwinding panic rather than raising.
    let (layout, num_qubits) = spec.mapping_layout(op.min_num_modes(), num_qubits)?;
    match spec.variant() {
        MultisetVariant::Sorted => Ok(map_sorted(op, layout, num_qubits)),
        MultisetVariant::Symmetrized => map_symmetrized(op, layout, num_qubits),
    }
}

/// Maps `op` under the sorted variant; see the module documentation.
fn map_sorted(op: &BosonOperator, layout: SlotLayout, num_qubits: u32) -> *mut ffi::QkObs {
    let chunks = op.iter().flat_map(move |term| {
        let coeff = term.coeff;
        let mut transitions = sorted_transitions(term.actions, term.modes, layout).into_iter();
        std::iter::from_fn(move || {
            let chunk: Vec<Transition> = transitions.by_ref().take(TRANSITIONS_PER_CHUNK).collect();
            (!chunk.is_empty()).then_some((coeff, chunk))
        })
    });

    // Each chunk is mapped without the coefficient of its term, which is applied in the one
    // `qk_obs_scaled_add_inplace` of `map_operator`, as the occupation mapper does.
    map_operator(chunks, num_qubits, |(coeff, transitions), num_qubits| {
        (
            map_transitions(transitions, num_qubits, layout),
            qk_coeff(*coeff),
        )
    })
}

/// Maps `op` under the symmetrized variant; see the module documentation.
fn map_symmetrized(
    op: &BosonOperator,
    layout: SlotLayout,
    num_qubits: u32,
) -> Result<*mut ffi::QkObs, MultisetSpecError> {
    // The sum over slots is the first-quantized form of a term in normal order only. The operator
    // is not reordered here: that would map a different representation than the caller gave.
    if !op.iter().all(|term| is_normal_ordered(term.actions)) {
        return Err(MultisetSpecError::NotNormalOrdered);
    }
    if !op.conserves_particle_number() {
        return Err(MultisetSpecError::NotNumberConserving);
    }
    Ok(map_operator(op.iter(), num_qubits, |term, num_qubits| {
        (
            map_symmetrized_term(term.actions, term.modes, num_qubits, layout),
            qk_coeff(term.coeff),
        )
    }))
}

/// Maps one normal-ordered, number-conserving term under the symmetrized variant, whose coefficient
/// is applied by the caller, onto a single observable.
fn map_symmetrized_term(
    actions: &[bool],
    modes: &[u32],
    num_qubits: u32,
    layout: SlotLayout,
) -> *mut ffi::QkObs {
    // On the symmetric subspace any pairing of the creators with the annihilators gives the same
    // operator, since each kind commutes among itself. Pairing them in sorted order makes the result
    // independent of how the commuting operators are listed, and pairs a creator with an
    // annihilator of the same mode wherever the term has both, which keeps that slot diagonal: a
    // projector instead of a transfer, with fewer Pauli terms.
    let mut creators = Vec::new();
    let mut annihilators = Vec::new();
    for (&is_creation, &mode) in actions.iter().zip(modes) {
        if is_creation {
            creators.push(mode);
        } else {
            annihilators.push(mode);
        }
    }
    creators.sort_unstable();
    annihilators.sort_unstable();
    debug_assert_eq!(creators.len(), annihilators.len());

    // Each pair moves one particle, in a slot of its own, from the label of `a_t` to that of `c_t`.
    let transfers: Vec<(u32, u32)> = creators
        .iter()
        .zip(&annihilators)
        .map(|(&c, &a)| (mode_label(c), mode_label(a)))
        .collect();

    let mut terms: Vec<EncodedTerm> = Vec::new();
    for_each_arrangement(layout.num_slots, transfers.len(), &mut |slots| {
        let factors = slots
            .iter()
            .zip(&transfers)
            .map(|(&slot, &(row, col))| (slot, row, col));
        terms.extend(slot_product(factors, 1.0, layout));
    });
    // The slots of an arrangement are not in ascending order, which `encoded_sum` sorts out.
    encoded_sum(num_qubits, terms)
}

/// Whether a term is in normal order: no creator stands to the right of an annihilator.
fn is_normal_ordered(actions: &[bool]) -> bool {
    actions.windows(2).all(|pair| pair[0] || !pair[1])
}

/// Calls `visit` with every ordered choice of `count` distinct slots out of `num_slots`.
///
/// There are `num_slots! / (num_slots - count)!` of them, and none if `count > num_slots`.
fn for_each_arrangement(num_slots: u32, count: usize, visit: &mut impl FnMut(&[u32])) {
    fn recurse(
        num_slots: u32,
        chosen: &mut Vec<u32>,
        count: usize,
        visit: &mut impl FnMut(&[u32]),
    ) {
        if chosen.len() == count {
            visit(chosen);
            return;
        }
        for slot in 0..num_slots {
            if !chosen.contains(&slot) {
                chosen.push(slot);
                recurse(num_slots, chosen, count, visit);
                chosen.pop();
            }
        }
    }
    recurse(num_slots, &mut Vec::with_capacity(count), count, visit);
}

/// Returns the transitions of one term under the sorted variant: one per state it does not
/// annihilate.
///
/// `actions` and `modes` list the ladder operators in operator order, so the last one acts first.
fn sorted_transitions(actions: &[bool], modes: &[u32], layout: SlotLayout) -> Vec<Transition> {
    let num_modes = layout.num_modes as usize;
    let max_total = i64::from(layout.num_slots);

    // Walk the ladder operators in the order they act. `need[i]` is the largest deficit of mode `i`
    // along the way, which its input occupation must cover; `rise` is the largest rise of the total.
    let mut need = vec![0u32; num_modes];
    let mut balance = vec![0i64; num_modes];
    let mut net = 0i64;
    let mut rise = 0i64;
    for (&is_creation, &mode) in actions.iter().zip(modes).rev() {
        let mode = mode as usize;
        if is_creation {
            balance[mode] += 1;
            net += 1;
            rise = rise.max(net);
        } else {
            balance[mode] -= 1;
            net -= 1;
            need[mode] = need[mode].max((-balance[mode]).max(0) as u32);
        }
    }
    let need_total: i64 = need.iter().map(|&n| i64::from(n)).sum();
    // The number of bosons that may be added on top of `need` without any step leaving the
    // truncation.
    let budget = max_total - need_total - rise;
    if budget < 0 {
        return Vec::new();
    }

    let mut transitions = Vec::new();
    let mut occupations = vec![0u32; num_modes];
    for_each_distribution(num_modes, budget as u32, &mut |extra| {
        for (occupation, (&need, &extra)) in occupations.iter_mut().zip(need.iter().zip(extra)) {
            *occupation = need + extra;
        }
        let col = layout
            .sorted_labels(&occupations)
            .expect("the enumerated states lie within the truncation");
        let amplitude = apply(actions, modes, &mut occupations)
            .expect("`need` covers every annihilator of the term");
        let row = layout
            .sorted_labels(&occupations)
            .expect("the step-by-step truncation keeps every state within it");
        transitions.push(Transition {
            row,
            col,
            amplitude,
        });
    });
    transitions
}

/// Applies a product of ladder operators to the Fock state `occupations`, in place.
///
/// Returns the amplitude, or `None` if an annihilator finds an empty mode.
fn apply(actions: &[bool], modes: &[u32], occupations: &mut [u32]) -> Option<f64> {
    let mut amplitude = 1.0;
    for (&is_creation, &mode) in actions.iter().zip(modes).rev() {
        let occupation = &mut occupations[mode as usize];
        if is_creation {
            // b† |n> = sqrt(n+1) |n+1>
            *occupation += 1;
            amplitude *= f64::from(*occupation).sqrt();
        } else if *occupation == 0 {
            // b |0> = 0
            return None;
        } else {
            // b |n> = sqrt(n) |n-1>
            amplitude *= f64::from(*occupation).sqrt();
            *occupation -= 1;
        }
    }
    Some(amplitude)
}

/// Calls `visit` with every way of distributing at most `budget` bosons over `num_modes` modes.
///
/// The distributions are visited in lexicographic order of their occupations, mode 0 first.
fn for_each_distribution(num_modes: usize, budget: u32, visit: &mut impl FnMut(&[u32])) {
    fn recurse(mode: usize, budget: u32, occupations: &mut [u32], visit: &mut impl FnMut(&[u32])) {
        if mode == occupations.len() {
            visit(occupations);
            return;
        }
        for count in 0..=budget {
            occupations[mode] = count;
            recurse(mode + 1, budget - count, occupations, visit);
        }
        occupations[mode] = 0;
    }
    let mut occupations = vec![0u32; num_modes];
    recurse(0, budget, &mut occupations, visit);
}

/// Maps a chunk of transitions, whose term coefficient is applied by the caller, onto one
/// observable.
fn map_transitions(
    transitions: &[Transition],
    num_qubits: u32,
    layout: SlotLayout,
) -> *mut ffi::QkObs {
    let mut terms: Vec<EncodedTerm> = Vec::new();
    for transition in transitions {
        let factors = (0..layout.num_slots).map(|slot| {
            let k = slot as usize;
            (slot, transition.row[k], transition.col[k])
        });
        terms.extend(slot_product(factors, transition.amplitude, layout));
    }
    // Slots were visited in ascending order and qubits within a slot likewise, so each term's
    // indices are already sorted.
    encoded_sum(num_qubits, terms)
}

/// Returns `scale` times the product of the matrix elements `|row><col|` of the given slots.
///
/// Each factor is `(slot, row, col)`, with the labels of the slot in the two states.
fn slot_product(
    factors: impl IntoIterator<Item = (u32, u32, u32)>,
    scale: f64,
    layout: SlotLayout,
) -> Vec<EncodedTerm> {
    let mut acc: Vec<EncodedTerm> = vec![(Vec::new(), Complex64::new(scale, 0.0))];
    for (slot, row, col) in factors {
        let encoded = encode_matrix_element(
            LevelBits::from(row),
            LevelBits::from(col),
            layout.slot_offset(slot),
            layout.slot_width,
            Complex64::new(1.0, 0.0),
            false,
        );
        acc = compose_disjoint(&acc, &encoded);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    const CRE: bool = true;
    const ANN: bool = false;

    fn layout(num_modes: u32, max_total: u32) -> SlotLayout {
        MultisetSpec::new(max_total, MultisetVariant::Sorted, Some(num_modes))
            .unwrap()
            .fixed_layout()
            .unwrap()
    }

    /// Counts the occupations of `num_modes` modes with at most `max_total` bosons.
    fn num_states(num_modes: u32, max_total: u32) -> usize {
        let mut count = 0;
        for_each_distribution(num_modes as usize, max_total, &mut |_| count += 1);
        count
    }

    #[test]
    fn test_for_each_distribution() {
        let mut seen = Vec::new();
        for_each_distribution(2, 2, &mut |occupations| seen.push(occupations.to_vec()));
        assert_eq!(
            seen,
            vec![
                vec![0, 0],
                vec![0, 1],
                vec![0, 2],
                vec![1, 0],
                vec![1, 1],
                vec![2, 0]
            ]
        );
        // binomial(N + p, p)
        assert_eq!(num_states(3, 3), 20);
        assert_eq!(num_states(4, 2), 15);
        // no modes: only the vacuum
        assert_eq!(num_states(0, 3), 1);
    }

    /// The identity keeps every state of the truncation, and nothing else.
    #[test]
    fn test_identity() {
        let transitions = sorted_transitions(&[], &[], layout(3, 2));
        assert_eq!(transitions.len(), num_states(3, 2));
        assert!(
            transitions
                .iter()
                .all(|t| t.row == t.col && t.amplitude == 1.0)
        );
    }

    /// `b†_1` raises mode 1 on every state below the top sector.
    #[test]
    fn test_creation() {
        let layout = layout(3, 2);
        let transitions = sorted_transitions(&[CRE], &[1], layout);
        // the states of at most one boson
        assert_eq!(transitions.len(), num_states(3, 1));
        let from_one = transitions
            .iter()
            .find(|t| t.col == vec![2, 0])
            .expect("|0,1,0> is raised");
        // labels: mode 1 is label 2
        assert_eq!(from_one.row, vec![2, 2]);
        assert!((from_one.amplitude - 2.0_f64.sqrt()).abs() < 1e-12);
        let from_mode_2 = transitions
            .iter()
            .find(|t| t.col == vec![3, 0])
            .expect("|0,0,1> is raised");
        // sorted: the new label 2 goes before the label 3
        assert_eq!(from_mode_2.row, vec![2, 3]);
        assert_eq!(from_mode_2.amplitude, 1.0);
    }

    /// `b_0 b†_0` rises before it falls, so it is truncated on the top sector.
    #[test]
    fn test_truncation_per_step() {
        let layout = layout(2, 2);
        // operator order: `b_0 b†_0`, so `b†_0` acts first
        let anti_normal = sorted_transitions(&[ANN, CRE], &[0, 0], layout);
        assert_eq!(anti_normal.len(), num_states(2, 1));
        // `b†_0 b_0` keeps every state with a boson in mode 0, the top sector included
        let normal = sorted_transitions(&[CRE, ANN], &[0, 0], layout);
        assert_eq!(normal.len(), 3);
        assert!(normal.iter().all(|t| t.row == t.col));
    }

    #[test]
    fn test_for_each_arrangement() {
        let mut seen = Vec::new();
        for_each_arrangement(3, 2, &mut |slots| seen.push(slots.to_vec()));
        assert_eq!(
            seen,
            vec![
                vec![0, 1],
                vec![0, 2],
                vec![1, 0],
                vec![1, 2],
                vec![2, 0],
                vec![2, 1]
            ]
        );
        let count = |num_slots, count| {
            let mut n = 0;
            for_each_arrangement(num_slots, count, &mut |_| n += 1);
            n
        };
        // the empty arrangement, once
        assert_eq!(count(3, 0), 1);
        assert_eq!(count(4, 1), 4);
        assert_eq!(count(4, 3), 24);
        assert_eq!(count(2, 3), 0);
    }

    /// An annihilator needs a boson; a term that needs more than the truncation is zero.
    #[test]
    fn test_need() {
        let layout = layout(2, 2);
        let transitions = sorted_transitions(&[ANN, ANN], &[1, 1], layout);
        assert_eq!(transitions.len(), 1);
        assert_eq!(transitions[0].col, vec![2, 2]);
        assert_eq!(transitions[0].row, vec![0, 0]);
        assert!((transitions[0].amplitude - 2.0_f64.sqrt()).abs() < 1e-12);
        assert!(sorted_transitions(&[ANN, ANN, ANN], &[1, 1, 1], layout).is_empty());
    }
}
