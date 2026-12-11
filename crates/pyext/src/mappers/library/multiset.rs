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

use super::into_py_obs;
use crate::mappers::multiset::spec::PyMultisetSpec;
use crate::operators::boson_operator::PyBosonOperator;
use pyo3::prelude::*;
use pyo3_stub_gen::derive::*;
use qiskit_bosons_core::mappers::library::multiset::boson_multiset_encoding;

/// Map a :class:`.BosonOperator` to a :class:`~qiskit.quantum_info.SparseObservable` in the
/// multiset encoding.
///
/// Args:
///     op: the bosonic operator to map.
///     spec: the :class:`.MultisetSpec` with the largest total boson number and the variant. There
///         is deliberately **no default** cutoff; see :ref:`multiset-truncation` below.
///     num_qubits: the number of qubits of the result. This may exceed what the slots need, in which
///         case the surplus qubits are idle and sit at the end. If omitted (``None``), the result
///         has exactly as many qubits as the slots need.
///
/// Returns:
///     The mapped qubit operator. Duplicate terms are merged as the result is assembled, with a
///     tolerance of :math:`10^{-15}` relative to the largest coefficient, so the result is typically
///     already simplified. It is `not` guaranteed to be in any particular order, nor to be free of
///     terms below that tolerance. Call
///     :meth:`~qiskit.quantum_info.SparseObservable.simplify` if you need the canonical form. This
///     does not affect the operator that the result represents.
///
/// Raises:
///     ValueError: if ``spec`` fixes its number of modes and ``op`` acts on a mode beyond the last.
///     ValueError: if ``num_qubits`` is smaller than the register the slots need.
///     ValueError: if ``spec`` uses :attr:`.MultisetVariant.SYMMETRIZED`, which this mapper does
///         not support yet.
///
/// .. rubric:: Definition
///
/// The multiset encoding truncates the `total` boson number to at most :math:`p` and stores a Fock
/// state as the labels of the modes of its bosons, one per slot; :class:`.MultisetSpec` describes
/// the conventions. A spec that leaves its number of modes open is applied to the
/// :meth:`~.BosonOperator.min_num_modes` modes of the operator, which decides the slot width; one
/// that fixes it keeps all of its modes.
///
/// Under :attr:`.MultisetVariant.SORTED`, every Fock state with at most :math:`p` bosons is a
/// single bitstring (see the variant for the details). A product of ladder operators maps such a
/// state to a multiple of one other state, or to zero, so the mapper lists the states that a term
/// does not annihilate and writes the term as one matrix element for each of them.
///
/// For example, with two modes and :math:`p = 2`, the hop :math:`b^\dagger_1 b_0` moves a boson
/// from mode 0 to mode 1. It annihilates every state without a boson in mode 0, which leaves three
/// matrix elements (mode :math:`i` is the label :math:`i + 1`, and 0 is an empty slot):
///
/// .. list-table::
///    :header-rows: 1
///
///    * - From
///      - Labels
///      - To
///      - Labels
///      - Amplitude
///    * - :math:`\lvert 1, 0 \rangle`
///      - (1, 0)
///      - :math:`\lvert 0, 1 \rangle`
///      - (2, 0)
///      - :math:`1`
///    * - :math:`\lvert 1, 1 \rangle`
///      - (1, 2)
///      - :math:`\lvert 0, 2 \rangle`
///      - (2, 2)
///      - :math:`\sqrt{2}`
///    * - :math:`\lvert 2, 0 \rangle`
///      - (1, 1)
///      - :math:`\lvert 1, 1 \rangle`
///      - (1, 2)
///      - :math:`\sqrt{2}`
///
/// So the term maps to
///
/// .. math::
///
///    b^\dagger_1 b_0 \mapsto \lvert 0, 1 \rangle\langle 1, 0 \rvert
///        + \sqrt{2} \, \lvert 0, 2 \rangle\langle 1, 1 \rvert
///        + \sqrt{2} \, \lvert 1, 1 \rangle\langle 2, 0 \rvert \, ,
///
/// with every state written out as the bitstring of its labels. Each matrix element is a product
/// over the slots, and each slot either keeps its label or changes it: in the last row, slot 0
/// keeps the label 1 and slot 1 changes from 1 to 2. On the qubits, a bit that stays the same
/// becomes a projector, :math:`\lvert 0 \rangle\langle 0 \rvert` or
/// :math:`\lvert 1 \rangle\langle 1 \rvert`, and a bit that flips becomes a transfer
/// :math:`(X \pm iY)/2`. A bitstring that is not a state appears in no matrix element, so the
/// mapped operator is exactly zero on it and never leaves the code space.
///
/// That is also its cost. A term has one matrix element per state it does not annihilate, and
/// :math:`N` modes with at most :math:`p` bosons have :math:`\binom{N + p}{p}` states. Moving one
/// boson can also change the labels of several slots at once, since inserting a label shifts every
/// label after it, and each flipped bit expands into two Pauli terms, so a matrix element that
/// flips :math:`f` qubits costs :math:`2^f` of them. The qubit count is logarithmic in :math:`N`,
/// but the number of terms is not, and this is a property of the encoding, not of the mapper. This
/// mapper is therefore an exact reference: for registers whose number of states is manageable, and
/// for checking circuits that act on the sorted register directly. Trotterizing its output does not
/// scale to large registers.
///
/// .. _multiset-truncation:
///
/// .. rubric:: Truncation
///
/// The product of ladder operators is truncated **step by step**, as for
/// :func:`~qiskit_bosons.mappers.library.occupation_encoding`: a creation operator applied to a
/// state that already holds :math:`p` bosons leaves the truncated space and gives zero.
/// Every other step is exact, so a term differs from the untruncated one only where its boson
/// number rises above :math:`p` along the way:
///
/// - A term in **normal order** (all creation operators to the left of the annihilation operators)
///   first lowers the boson number and then raises it, so it never rises above the larger of the
///   boson numbers of the two states it connects. It maps exactly between every pair of states
///   within the truncation, whether or not it conserves the boson number.
/// - A term in any other order can rise above both. For example :math:`b b^\dagger` gives zero on
///   the top sector, where :math:`b^\dagger` leaves the truncation, instead of the :math:`n + 1` of
///   :math:`b^\dagger b + 1`. As with the occupation encoding, mapping does not commute with normal
///   ordering here, and the two agree on every state far enough below the top for the term to stay
///   within the truncation.
///
/// .. warning::
///    The cutoff must bound the total boson number **reachable** under the operator being
///    simulated, not merely that of the initial state. An operator that conserves the boson number
///    never leaves the sector of its initial state, so a cutoff of its initial boson number
///    suffices if the operator is in normal order. A term in another order, such as
///    :math:`b b^\dagger`, passes through one more boson on its way and is truncated on the top
///    sector, as above. Bring an operator into normal order with
///    :meth:`~.BosonOperator.normal_ordered` before mapping it.
///
/// .. rubric:: Usage
///
/// The number operator :math:`n_0 = b^\dagger_0 b_0` is diagonal, so it maps to a weighted sum of
/// projectors onto the states with a boson in mode 0. With two modes, each slot takes two qubits:
///
/// .. doctest::
///
///     >>> from qiskit_bosons.mappers import MultisetSpec
///     >>> from qiskit_bosons.mappers.library import multiset_encoding
///     >>> from qiskit_bosons.operators import BosonOperator, ann, cre
///     >>> spec = MultisetSpec(2, "sorted", num_modes=2)
///     >>> n0 = BosonOperator.from_dict({(cre(0), ann(0)): 1.0})
///     >>> obs = multiset_encoding(n0, spec)
///     >>> obs.num_qubits
///     4
///
/// Every term acts on all four qubits, and in its label ``1`` is the projector
/// :math:`\lvert 1 \rangle\langle 1 \rvert` and ``0`` is :math:`\lvert 0 \rangle\langle 0 \rvert`,
/// so each term projects onto one bitstring. A label of
/// :meth:`~qiskit.quantum_info.SparseObservable.to_sparse_list` lists the qubits from qubit 0 up, so
/// reversed it is the bitstring in Qiskit's order, which
/// :meth:`.MultisetSpec.bitstring_to_occupations` decodes:
///
/// .. doctest::
///
///     >>> sorted(
///     ...     (spec.bitstring_to_occupations(label[::-1]), round(coeff.real, 6))
///     ...     for label, _, coeff in obs.to_sparse_list()
///     ... )
///     [([1, 0], 1.0), ([1, 1], 1.0), ([2, 0], 2.0)]
///
/// These are the states with a boson in mode 0, each weighted by the number of its bosons in mode
/// 0. The vacuum and :math:`\lvert 0, 1 \rangle` have no term, as their eigenvalue is zero.
#[gen_stub_pyfunction(module = "qiskit_bosons._lib.mappers.mappers_library.multiset")]
#[pyfunction(name = "multiset_encoding")]
#[pyo3(signature = (op, spec, num_qubits=None))]
#[gen_stub(override_return_type(type_repr="qiskit.quantum_info.SparseObservable", imports=("qiskit.quantum_info")))]
pub fn py_multiset_encoding(
    // Borrowed rather than taken by value: a by-value `#[pyclass]` argument is cloned out of the
    // Python object, which would duplicate every term buffer of the operator purely to read it.
    op: PyRef<'_, PyBosonOperator>,
    spec: PyRef<'_, PyMultisetSpec>,
    num_qubits: Option<u32>,
) -> PyResult<Py<PyAny>> {
    let obs =
        boson_multiset_encoding(&op.inner, &spec.inner, num_qubits).map_err(crate::value_err)?;
    Ok(unsafe { into_py_obs(obs) })
}

#[pymodule]
pub mod multiset {
    #[pymodule_export]
    use super::py_multiset_encoding;
}
