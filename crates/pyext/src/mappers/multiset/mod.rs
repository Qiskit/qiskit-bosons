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

pub mod spec;
pub mod variant;

// Named after its parent, as `mappers_library` is: a `#[pymodule]` defines a global `PyInit_<name>`
// symbol, and this leaves `multiset` to the module of the mapper in the library.
#[pymodule]
pub mod mappers_multiset {
    #[pymodule_export]
    use super::spec::PyMultisetSpec;

    #[pymodule_export]
    use super::variant::PyMultisetVariant;
}
