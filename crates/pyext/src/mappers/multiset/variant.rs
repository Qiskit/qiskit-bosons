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

use pyo3::prelude::*;
use pyo3_stub_gen::derive::*;
use qiskit_bosons_core::mappers::multiset::spec::MultisetVariant;

/// How the labels of a Fock state are arranged on the slots of a multiset-encoded register.
///
/// Both variants store a state with at most :math:`p` bosons in :math:`p` slots, each holding the
/// label of the mode of one boson (see :class:`.MultisetSpec`). They share the slots, the labels and
/// the qubit count, and differ in which states of the slots stand for a Fock state.
///
/// .. list-table::
///    :header-rows: 1
///
///    * - Variant
///      - A Fock state is
///      - Operators
///    * - :attr:`SORTED`
///      - the one bitstring with the labels in ascending order and the empty slots last
///      - any, including those that change the boson number
///    * - :attr:`SYMMETRIZED`
///      - the normalized symmetric superposition of all orderings of its labels over the slots
///        (first quantization)
///      - those that conserve the boson number
///
/// Every function that takes a variant also accepts its string name, which is what :func:`str`
/// returns: ``"sorted"`` or ``"symmetrized"``. :meth:`from_name` is the inverse:
///
/// .. doctest::
///
///     >>> from qiskit_bosons.mappers import MultisetVariant
///     >>> str(MultisetVariant.SORTED)
///     'sorted'
///     >>> MultisetVariant.from_name("symmetrized")
///     MultisetVariant.SYMMETRIZED
///
/// A name that is not recognized raises a :class:`ValueError`.
#[gen_stub_pyclass_enum(module = "qiskit_bosons._lib.mappers.mappers_multiset")]
#[pyclass(
    module = "qiskit_bosons.mappers.multiset",
    name = "MultisetVariant",
    frozen,
    eq,
    eq_int,
    hash
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PyMultisetVariant {
    /// The labels in ascending order, with the empty slots last.
    ///
    /// Each Fock state is exactly one bitstring of the slots: the labels of its bosons, sorted. For
    /// example, :math:`\lvert 0, 2, 0, 1 \rangle` of four modes in four slots is the labels
    /// :math:`(2, 2, 4, 0)`. So a state is prepared with :math:`X` gates and a sample decodes to one
    /// state. Every other bitstring, with unsorted labels, a label beyond the last mode or an empty
    /// slot before an occupied one, stands for no state.
    ///
    /// Operators of every kind can be mapped, including those that change the boson number. Moving
    /// one boson can change the labels of several slots at once, though, since inserting a label
    /// shifts every label after it, so an operator maps to terms over whole groups of slots.
    #[pyo3(name = "SORTED")]
    Sorted,
    /// The symmetric superposition of all orderings of the labels over the slots.
    ///
    /// A Fock state with :math:`T` bosons is the normalized symmetric superposition of all
    /// orderings of its :math:`T` labels and :math:`p - T` empty labels. This is first
    /// quantization: the :math:`p` slots are particles, each in one of :math:`N + 1`
    /// single-particle states, the :math:`N` modes and the empty label. The empty label is a
    /// reservoir for the bosons that are in no mode, so every Fock state, the vacuum included, has
    /// all :math:`p` particles.
    ///
    /// An operator that conserves the boson number moves particles between modes, one slot at a
    /// time, so it maps to far fewer terms than under :attr:`SORTED`, however many modes there are.
    /// An operator that changes the boson number would have to move particles into or out of the
    /// reservoir, which no such sum over slots does, so it cannot be mapped.
    ///
    /// Only the symmetric states of the slots stand for Fock states, and every ordering of the
    /// labels in a sample stands for the same one. A mapped operator maps the symmetric states to
    /// each other; on the other states of the slots, it has no bosonic meaning.
    #[pyo3(name = "SYMMETRIZED")]
    Symmetrized,
}

impl PyMultisetVariant {
    /// Returns the native variant this one stands for.
    pub fn inner(self) -> MultisetVariant {
        match self {
            PyMultisetVariant::Sorted => MultisetVariant::Sorted,
            PyMultisetVariant::Symmetrized => MultisetVariant::Symmetrized,
        }
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            PyMultisetVariant::Sorted => "sorted",
            PyMultisetVariant::Symmetrized => "symmetrized",
        }
    }

    fn parse(name: &str) -> PyResult<Self> {
        match name {
            "sorted" => Ok(PyMultisetVariant::Sorted),
            "symmetrized" => Ok(PyMultisetVariant::Symmetrized),
            other => Err(crate::value_err(format!(
                "unknown multiset variant {other:?}; expected one of 'sorted', 'symmetrized'"
            ))),
        }
    }
}

impl From<MultisetVariant> for PyMultisetVariant {
    fn from(variant: MultisetVariant) -> Self {
        match variant {
            MultisetVariant::Sorted => PyMultisetVariant::Sorted,
            MultisetVariant::Symmetrized => PyMultisetVariant::Symmetrized,
        }
    }
}

#[gen_stub_pymethods]
#[pymethods]
impl PyMultisetVariant {
    /// Returns the variant with the given string name.
    ///
    /// Args:
    ///     name: ``"sorted"`` or ``"symmetrized"``.
    ///
    /// Raises:
    ///     ValueError: if ``name`` is not a recognized name.
    #[staticmethod]
    pub fn from_name(name: &str) -> PyResult<Self> {
        Self::parse(name)
    }

    fn __str__(&self) -> &'static str {
        self.name()
    }

    /// Returns the callable and arguments that rebuild this variant when unpickled.
    fn __reduce__<'py>(&self, py: Python<'py>) -> PyResult<(Bound<'py, PyAny>, (&'static str,))> {
        let from_name = py.get_type::<Self>().getattr("from_name")?;
        Ok((from_name, (self.name(),)))
    }

    pub(crate) fn __repr__(&self) -> String {
        let variant = match self {
            PyMultisetVariant::Sorted => "SORTED",
            PyMultisetVariant::Symmetrized => "SYMMETRIZED",
        };
        format!("MultisetVariant.{variant}")
    }
}

/// A multiset variant given either as a [`PyMultisetVariant`] or as its string name.
#[derive(FromPyObject)]
pub enum VariantArg {
    Variant(PyMultisetVariant),
    Name(String),
}

impl VariantArg {
    /// Resolves the argument to the native variant, raising a `ValueError` for an unknown name.
    pub fn resolve(self) -> PyResult<MultisetVariant> {
        match self {
            VariantArg::Variant(variant) => Ok(variant.inner()),
            VariantArg::Name(name) => Ok(PyMultisetVariant::parse(&name)?.inner()),
        }
    }
}
