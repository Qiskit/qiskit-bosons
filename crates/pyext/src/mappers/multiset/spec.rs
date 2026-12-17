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

use super::variant::{PyMultisetVariant, VariantArg};
use pyo3::prelude::*;
use pyo3_stub_gen::derive::*;
use qiskit_bosons_core::mappers::multiset::spec::{MultisetSpec, MultisetVariant, SlotLayout};

/// The constructor arguments `(max_total, variant name, num_modes)` that `__reduce__` hands back.
type SpecArgs = (u32, &'static str, Option<u32>);

/// The truncation of a register of bosonic modes to a total boson number, stored as a multiset.
///
/// The occupation encoding of a :class:`.LevelSpec` truncates every mode on its own, so a register
/// of :math:`N` modes costs qubits linear in :math:`N`. A multiset spec truncates the `total` boson
/// number instead, to at most :math:`p` = ``max_total``. A Fock state is then the multiset of its
/// occupied modes, and that multiset is stored in :math:`p` `slots`, each holding the label of the
/// mode of one boson in :math:`w = \lceil \log_2(N + 1) \rceil` qubits, the slot width. That is
/// :math:`p \, w` qubits in total, logarithmic in :math:`N`, which pays off when there are many
/// modes and few bosons.
///
/// .. rubric:: Conventions
///
/// - Mode :math:`i` is stored as the label :math:`i + 1`, and the label :math:`0` marks an empty
///   slot. A state with fewer than :math:`p` bosons leaves some slots empty, and the vacuum leaves
///   all of them empty, so the all-zero register is the vacuum. Each slot has to tell the
///   :math:`N` modes and "empty" apart, hence the :math:`N + 1` in the slot width.
/// - Within a slot, the label is stored in binary and little-endian: qubit :math:`q` of the slot is
///   bit :math:`q` of the label.
/// - Slot :math:`k` occupies the qubits :math:`k w` to :math:`(k + 1) w - 1`, so slot 0 sits on the
///   lowest qubits. Surplus qubits of a wider register are idle and sit at the end.
/// - Under :attr:`.MultisetVariant.SORTED` the labels are in ascending order, with the empty slots
///   last. Under :attr:`.MultisetVariant.SYMMETRIZED` a state is the symmetric superposition of all
///   orderings of its labels.
///
/// For example, :math:`\lvert 0, 2, 0, 1 \rangle` of four modes holds two bosons in mode 1 and one
/// in mode 3, the multiset :math:`\{1, 1, 3\}`. With :math:`p = 4` slots that is the labels
/// :math:`(2, 2, 4, 0)`, each in :math:`w = 3` qubits:
///
/// .. doctest::
///
///     >>> from qiskit_bosons.mappers import MultisetSpec
///     >>> spec = MultisetSpec(4, "sorted", num_modes=4)
///     >>> spec.slot_width, spec.total_width
///     (3, 12)
///     >>> spec.occupations_to_bitstring([0, 2, 0, 1])
///     '000100010010'
///     >>> spec.bitstring_to_occupations("000100010010")
///     [0, 2, 0, 1]
///     >>> spec.occupations_to_bitstring([0, 0, 0, 0])
///     '000000000000'
///
/// The bitstring is in Qiskit's order, with the highest qubit first: from the left, slot 3 holds
/// ``000`` (empty), slot 2 holds ``100`` (label 4), and slots 1 and 0 hold ``010`` (label 2).
///
/// .. rubric:: Truncation
///
/// There is deliberately **no default** for ``max_total``: truncation is a physical modeling
/// decision, and the cutoff must bound the total boson number `reachable` under the operator being
/// simulated, not merely that of the initial state. An operator that conserves the boson number
/// never leaves the sector of its initial state, so a cutoff of its initial boson number suffices
/// if the operator is in normal order. A term in another order, such as :math:`b b^\dagger`, passes
/// through more bosons on its way than either state it connects holds, and is truncated there.
///
/// The number of modes may be left open (``None``), in which case it is fixed by whatever the spec
/// is applied to, like a :class:`.LevelSpec` built from a single cutoff. It decides the slot width,
/// so the properties and methods that depend on it raise until :meth:`resolve` fixes it.
///
/// Args:
///     max_total: the largest total boson number :math:`p`, which is the number of slots.
///     variant: how the labels of a state are arranged on the slots, either a
///         :class:`.MultisetVariant` or its string name. There is no default, since the variants
///         support different operators.
///     num_modes: the number of modes :math:`N`, or ``None`` to leave it open.
///
/// Raises:
///     ValueError: if ``max_total`` or ``num_modes`` is zero.
///     ValueError: if the register would exceed the number of qubits that can be addressed.
///     ValueError: if ``variant`` is a string that is not a recognized name.
///     TypeError: if ``variant`` is neither a :class:`.MultisetVariant` nor a string.
#[gen_stub_pyclass]
#[gen_stub(module = "qiskit_bosons._lib.mappers.mappers_multiset")]
#[pyclass(
    module = "qiskit_bosons.mappers.multiset",
    name = "MultisetSpec",
    frozen,
    eq,
    hash
)]
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PyMultisetSpec {
    pub inner: MultisetSpec,
}

#[gen_stub_pymethods]
#[pymethods]
impl PyMultisetSpec {
    #[new]
    #[pyo3(signature = (max_total, variant, num_modes=None))]
    fn new(
        max_total: u32,
        // `MultisetVariant` lives in the same stub module, so naming it needs no import.
        #[gen_stub(override_type(type_repr = "MultisetVariant | str"))] variant: VariantArg,
        num_modes: Option<u32>,
    ) -> PyResult<Self> {
        let inner = MultisetSpec::new(max_total, variant.resolve()?, num_modes)
            .map_err(crate::value_err)?;
        Ok(Self { inner })
    }

    /// The largest total boson number, which is the number of slots.
    #[getter]
    fn max_total(&self) -> u32 {
        self.inner.max_total()
    }

    /// The :class:`.MultisetVariant` of this spec.
    #[getter]
    fn variant(&self) -> PyMultisetVariant {
        self.inner.variant().into()
    }

    /// The number of modes this spec covers, or ``None`` if it leaves that open.
    #[getter]
    fn num_modes(&self) -> Option<u32> {
        self.inner.num_modes()
    }

    /// The number of qubits of one slot, :math:`\lceil \log_2(N + 1) \rceil` for :math:`N` modes.
    ///
    /// Raises:
    ///     ValueError: if the number of modes is open. Use :meth:`resolve` to fix it first.
    #[getter]
    fn slot_width(&self) -> PyResult<u32> {
        Ok(self.layout()?.slot_width)
    }

    /// The number of qubits all slots together occupy, :attr:`max_total` times :attr:`slot_width`.
    ///
    /// Raises:
    ///     ValueError: if the number of modes is open. Use :meth:`resolve` to fix it first.
    #[getter]
    fn total_width(&self) -> PyResult<u32> {
        Ok(self.layout()?.total_width)
    }

    /// Returns this spec applied to exactly ``num_modes`` modes.
    ///
    /// .. doctest::
    ///
    ///     >>> from qiskit_bosons.mappers import MultisetSpec
    ///     >>> MultisetSpec(4, "sorted").resolve(64).total_width
    ///     28
    ///
    /// Args:
    ///     num_modes: the number of modes.
    ///
    /// Returns:
    ///     A spec that covers ``num_modes`` modes.
    ///
    /// Raises:
    ///     ValueError: if the spec already covers a different number of modes.
    ///     ValueError: if ``num_modes`` is zero.
    fn resolve(&self, num_modes: u32) -> PyResult<Self> {
        let inner = self.inner.resolve(num_modes).map_err(crate::value_err)?;
        Ok(Self { inner })
    }

    /// Returns the bitstring that stores a Fock state under the sorted variant.
    ///
    /// Args:
    ///     occupations: the number of bosons in every mode, one entry per mode.
    ///
    /// Returns:
    ///     The state of the :attr:`total_width` qubits of the slots, as a string of ``0`` and
    ///     ``1`` in Qiskit's order, with the highest qubit first.
    ///
    /// Raises:
    ///     ValueError: if the number of modes is open.
    ///     ValueError: if ``occupations`` does not have one entry per mode.
    ///     ValueError: if the state holds more than :attr:`max_total` bosons.
    ///     ValueError: if the variant is :attr:`.MultisetVariant.SYMMETRIZED`, under which a Fock
    ///         state is a superposition of bitstrings and not a single one.
    fn occupations_to_bitstring(&self, occupations: Vec<u32>) -> PyResult<String> {
        if self.inner.variant() == MultisetVariant::Symmetrized {
            return Err(crate::value_err(
                "under the symmetrized variant a Fock state is a superposition of bitstrings, \
                 one per ordering of its labels, so it has no single bitstring",
            ));
        }
        let layout = self.layout()?;
        let labels = layout
            .sorted_labels(&occupations)
            .map_err(crate::value_err)?;
        let bits = layout.labels_to_bits(&labels);
        // Qiskit prints the highest qubit first
        Ok(bits
            .iter()
            .rev()
            .map(|&bit| if bit { '1' } else { '0' })
            .collect())
    }

    /// Returns the Fock state that a bitstring of the slots stands for.
    ///
    /// This decodes a measurement of the slots. Under :attr:`.MultisetVariant.SYMMETRIZED`, every
    /// ordering of the labels stands for the same state, so the labels are only counted:
    ///
    /// .. doctest::
    ///
    ///     >>> from qiskit_bosons.mappers import MultisetSpec
    ///     >>> spec = MultisetSpec(2, "symmetrized", num_modes=3)
    ///     >>> spec.bitstring_to_occupations("0110"), spec.bitstring_to_occupations("1001")
    ///     ([1, 1, 0], [1, 1, 0])
    ///
    /// Under :attr:`.MultisetVariant.SORTED` only the sorted ordering stands for a state, so the
    /// second bitstring above would raise an error there.
    ///
    /// Args:
    ///     bitstring: the state of the :attr:`total_width` qubits of the slots, as a string of
    ///         ``0`` and ``1`` in Qiskit's order, with the highest qubit first. When the slots are
    ///         part of a wider register, pass only their part of the bitstring.
    ///
    /// Returns:
    ///     The number of bosons in every mode.
    ///
    /// Raises:
    ///     ValueError: if the number of modes is open.
    ///     ValueError: if ``bitstring`` does not have one character ``0`` or ``1`` per qubit of the
    ///         slots.
    ///     ValueError: if a slot holds a label beyond the last mode.
    ///     ValueError: under :attr:`.MultisetVariant.SORTED`, if the labels are not sorted.
    fn bitstring_to_occupations(&self, bitstring: &str) -> PyResult<Vec<u32>> {
        let layout = self.layout()?;
        let mut bits = Vec::with_capacity(bitstring.len());
        // Qiskit prints the highest qubit first
        for character in bitstring.chars().rev() {
            match character {
                '0' => bits.push(false),
                '1' => bits.push(true),
                other => {
                    return Err(crate::value_err(format!(
                        "a bitstring holds only '0' and '1', but {other:?} was found"
                    )));
                }
            }
        }
        let labels = layout.bits_to_labels(&bits).map_err(crate::value_err)?;
        layout
            .occupations(&labels, self.inner.variant())
            .map_err(crate::value_err)
    }

    fn __repr__(&self) -> String {
        let variant = self.variant().__repr__();
        match self.inner.num_modes() {
            Some(num_modes) => format!(
                "MultisetSpec({}, {variant}, num_modes={num_modes})",
                self.inner.max_total()
            ),
            None => format!("MultisetSpec({}, {variant})", self.inner.max_total()),
        }
    }

    /// Returns the callable and arguments that rebuild this spec when unpickled.
    fn __reduce__<'py>(&self, py: Python<'py>) -> PyResult<(Bound<'py, PyAny>, SpecArgs)> {
        let cls = py.get_type::<Self>().into_any();
        Ok((
            cls,
            (
                self.inner.max_total(),
                self.variant().name(),
                self.inner.num_modes(),
            ),
        ))
    }
}

impl PyMultisetSpec {
    fn layout(&self) -> PyResult<SlotLayout> {
        self.inner.fixed_layout().ok_or_else(|| {
            crate::value_err(
                "this spec leaves its number of modes open, which decides the slot width; call \
                 `resolve(num_modes)` first",
            )
        })
    }
}
