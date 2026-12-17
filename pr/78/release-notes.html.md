```rst
```

<a id="release-notes"></a>

# Release Notes

<a id="release-notes-upcoming-release-78-merge"></a>

## Upcoming release (`78/merge`)

<a id="release-notes-upcoming-release-78-merge-python-api-features"></a>

### Python API Features

- Added `expand_projectors()`, a mapper function adapter next
  to `simplify()` and
  `group_wise()`. It expands the projectors of a mapped
  operator into Pauli terms and merges the ones that coincide, keeping the order in which the
  terms first appear.

  This matters for groups that combine terms which do not commute with the projectors they
  contain, for instance the hopping and density terms of a spin-1/2 chain written with hard-core
  bosons. [`PauliEvolutionGate`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.PauliEvolutionGate) expands a projector only while
  synthesizing the gate, and does so term by term, so the pieces that cancel are rotated one by one
  between the terms they do not commute with. A group that is exactly solvable as a sum of
  commuting Paulis then no longer produces its exact evolution, and `simplify` cannot help
  because it merges before the expansion. Wrap the mapper inside `group_wise`:
  ```default
  MapperFnEvolutionSynthesis(group_wise(expand_projectors(mapper_fn)))
  ```

  The expansion is exponential in the number of qubits that a diagonal term acts on, so it is
  meant for the compact encodings or a small cutoff.

- [`Evolution`](stubs/qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution) has a new `equiv` method, which compares
  two evolutions up to a tolerance on their times and their operators, and its instances are now
  hashable.

- Added the multiset encoding, which truncates the *total* boson number of a register rather
  than every mode on its own. A Fock state with at most $p$ bosons is stored in $p$
  slots, each holding the label of the mode of one boson, so a register of $N$ modes takes
  $p \lceil \log_2(N + 1) \rceil$ qubits. That is logarithmic in $N$, which pays off
  for many modes and few bosons.
  - [`MultisetSpec`](stubs/qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) and
    [`MultisetVariant`](stubs/qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant) describe the encoding. The sorted variant
    stores one bitstring per state and supports any operator. The symmetrized variant stores the
    symmetric superposition of all orderings and supports operators that conserve the boson
    number, with a number of mapped terms that does not grow with $N$.
  - [`multiset_encoding()`](stubs/qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding) maps a
    [`BosonOperator`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator) to qubits under either variant.
  - [`generate_preset_multiset_pass_manager()`](stubs/qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager.html.md#qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager) transpiles a
    bosonic circuit under the encoding.

  The encoding saves qubits but costs more gates than the occupation encodings. The guide
  [Encode bosons as multisets](guides/multiset_encoding.html.md#multiset-encoding-explanation) explains when it pays off and how to use it.

- Added native synthesis for the multiset encoding: [`MultisetEvolutionSynthesis`](stubs/qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis),
  registered as `Evolution.Multiset`, builds an evolution from reversible circuits on the slots
  instead of mapping its operator to Pauli terms. It supports groups that are diagonal in the Fock
  basis and groups of one word and its adjoint, such as a hopping term. To use it, pass
  `evolution_method="Multiset"` to
  [`generate_preset_multiset_pass_manager()`](stubs/qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager.html.md#qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager), whose new
  `evolution_method` argument names the plugin that synthesizes every evolution.

  The native circuits need helper qubits, which the new `num_ancillas` argument of the preset
  and of [`MultisetB2QLayout`](stubs/qiskit_bosons.transpiler.passes.MultisetB2QLayout.html.md#qiskit_bosons.transpiler.passes.MultisetB2QLayout) reserves. With them, symmetrized Fock states are also
  prepared by a recursion whose cost grows polynomially, instead of exponentially, with the size
  of the register. The guide [Encode bosons as multisets](guides/multiset_encoding.html.md#multiset-encoding-explanation) shows when the native route pays
  off.

<a id="release-notes-upcoming-release-78-merge-python-api-upgrade-notes"></a>

### Python API Upgrade Notes

- [`MergeEvolutions`](stubs/qiskit_bosons.transpiler.passes.MergeEvolutions.html.md#qiskit_bosons.transpiler.passes.MergeEvolutions) now merges two neighboring
  [`Evolution`](stubs/qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution) gates whose operators are
  [`equiv()`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.equiv), that is equal in normal order, such as
  $b b^\dagger$ and $b^\dagger b + 1$. Before, it merged only operators that were the
  same products of ladder operators as written. A bosonic circuit lives in the untruncated algebra,
  where the merge is exact. The truncation that lowering to qubits introduces does not commute
  with normal ordering, so the lowered circuit of such a merge can differ from the one of the
  unmerged gates on the highest level of a mode, which is an artifact of the cutoff either way.
  To keep the lowered circuit the same with and without the pass, write the operators of
  evolutions on the same modes in one order, for example in normal order.

- Group indices with a gap are now rejected. The indices of
  [`groups`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.groups) must form the contiguous range
  `0, 1, ..., num_groups() - 1`, with every index up to the largest one carried by at least one
  term. Assigning the attribute, calling
  [`from_terms_with_groups()`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.from_terms_with_groups) or unpickling an operator
  with indices such as `[0, 2]` now raises a `ValueError` that names the first missing index.

  Everything that consumes a grouping counts its groups with
  [`num_groups()`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.num_groups), which is the largest index plus one,
  so a gap used to be an empty group: it had an entry of its own in the results of
  [`group_coeff_means()`](stubs/qiskit_bosons.operators.terms.group_coeff_means.html.md#qiskit_bosons.operators.terms.group_coeff_means) and the other per-group functions, and
  needed one in the `weights` of
  [`BosonicQDrift`](stubs/qiskit_bosons.circuit.library.synthesis.BosonicQDrift.html.md#qiskit_bosons.circuit.library.synthesis.BosonicQDrift). If your indices have gaps,
  number the groups again, for example with
  `{index: new for new, index in enumerate(sorted(set(groups)))}`.

- The second argument that `MapperFnEvolutionSynthesis`
  passes to its `mapper_fn` is
  now the number of modes of the bosonic register. It used to be the number of qubits of the
  register that encodes it. A mapper that computes a width from this number has to be updated, for
  example one that passes it on to [`occupation_encoding()`](stubs/qiskit_bosons.mappers.library.occupation_encoding.html.md#qiskit_bosons.mappers.library.occupation_encoding) as
  `num_qubits`. Map at the width that the spec needs for that many modes instead:
  ```default
  def mapper_fn(operator, num_modes):
      return occupation_encoding(operator, spec, spec.resolve(num_modes).total_width)
  ```

  The plugin pads the result of the mapper with the identity to the width of the qubit register,
  so the surplus qubits of a wider register stay idle, and raises a `ValueError` if the result
  has more qubits than the register. Where the number of modes differs from the number of qubits,
  which is the case for every occupation encoding with more than one qubit per mode, the plugin
  emits a `MapperArgumentChangedWarning`. Once your mapper is updated, silence it with:
  ```default
  from qiskit_bosons.transpiler.passes import MapperArgumentChangedWarning
  warnings.filterwarnings("ignore", category=MapperArgumentChangedWarning)
  ```

  This warning class is transitional: it, and the warning itself, may be removed in any future
  release without a further deprecation period.

<a id="release-notes-upcoming-release-78-merge-build-system-changes"></a>

### Build System Changes

- The Python build backend is now [maturin](https://www.maturin.rs/) instead of
  `setuptools` with `setuptools-rust`, and `setup.py` no longer exists. Installing with
  `pip install .` or `pip install -e .` works as before, but when building from source:
  * The `SETUPTOOLS_RUST_CARGO_PROFILE` and `RUST_DEBUG` environment variables no longer have
    any effect. Editable installs still compile in debug mode by default; to compile them in
    release mode, pass the profile to `maturin` instead:
    ```sh
    MATURIN_PEP517_ARGS="--profile release" pip install -e .
    ```
  * To rebuild only the Rust extension module of an editable install, replace
    `python setup.py build_rust --inplace [--release]` with
    `maturin develop --skip-install [--release]`, or run `make pyext-dev` (debug mode) or
    `make pyext` (release mode).
  * In an existing source checkout, delete two leftovers of the old build backend, or they keep
    shadowing every new build: the extension module (for example,
    `python/qiskit_bosons/_lib.cpython-313-x86_64-linux-gnu.so`, which Python imports before
    the new `_lib.abi3.so`) and the `python/qiskit_bosons.egg-info` directory (whose entry
    points go stale). `make pyext` and `make pyext-dev` delete both for you.

<a id="release-notes-upcoming-release-78-merge-bug-fixes"></a>

### Bug Fixes

- Two [`Evolution`](stubs/qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution) gates for the same time on as many modes
  no longer compare equal when their operators differ. The gate used Qiskit’s equality of
  instructions, which compares the parameters and the definitions but not the operator, which is
  no parameter. It now compares its number of modes, its time and its operator, the latter with
  [`equiv()`](stubs/qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.equiv), that is in the algebra of the bosons,
  where the circuit lives: $b b^\dagger$ and $b^\dagger b + 1$ are the same operator,
  and the order of the terms does not matter. The truncation of a mode only enters when the
  circuit is lowered to qubits. The [`synthesis`](stubs/qiskit_bosons.circuit.BosonicGate.html.md#qiskit_bosons.circuit.BosonicGate.synthesis) and
  [`atomic`](stubs/qiskit_bosons.circuit.BosonicGate.html.md#qiskit_bosons.circuit.BosonicGate.atomic) flag are not compared: they decide how the
  gate is broken down, not what it is.

- The [`OperatorTrait`](stubs/qiskit_bosons.operators.OperatorTrait.html.md#qiskit_bosons.operators.OperatorTrait) protocol now declares `__truediv__` and `__itruediv__` instead of
  `__div__` and `__idiv__`, matching what every operator class implements. Type checkers now
  accept `op / x` and `op /= x` on values annotated as [`OperatorTrait`](stubs/qiskit_bosons.operators.OperatorTrait.html.md#qiskit_bosons.operators.OperatorTrait), and the
  concrete operator classes now conform to the protocol.

- [`BosonicLieTrotter`](stubs/qiskit_bosons.circuit.library.synthesis.BosonicLieTrotter.html.md#qiskit_bosons.circuit.library.synthesis.BosonicLieTrotter) and
  [`BosonicSuzukiTrotter`](stubs/qiskit_bosons.circuit.library.synthesis.BosonicSuzukiTrotter.html.md#qiskit_bosons.circuit.library.synthesis.BosonicSuzukiTrotter) no longer produce a
  circuit that cannot be lowered to qubits when a factor of the evolved operator acts on no mode.
  This is the case for a constant term, which normal ordering produces (for example from
  $b b^\dagger = b^\dagger b + 1$), whether it forms a group of its own or the operator is
  split term by term. Each factor was emitted as an [`Evolution`](stubs/qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution)
  gate on the modes it acts on, so such a factor became a gate on no modes, and the boson-to-qubit
  synthesis failed with `KeyError: 'pop from an empty set'`. The exponential $e^{-i t c}$
  of a constant $c$ is a global phase, which is now added to the phase of the synthesized
  circuit. A constant with a complex coefficient, whose evolution is not unitary, raises a
  `ValueError`.

<a id="release-notes-upcoming-release-78-merge-other-notes"></a>

### Other Notes

- The source distribution (sdist) now contains the Rust sources (`Cargo.toml`, `Cargo.lock`
  and the `crates/` directory), so `pip install` can build `qiskit-bosons` from it.
  Previous source distributions lacked them and could not be built.

<a id="release-notes-0-1-0a1"></a>

## 0.1.0a1

<a id="release-notes-0-1-0a1-prelude"></a>

### Prelude

This is the first release of Qiskit Bosons, an extension of Qiskit with tools for bosonic
systems.  It provides a bosonic operator data structure, a framework and library for encoding
those operators into qubits (mappers), and a framework and library for bosonic circuits that a
transpilation pipeline synthesizes into qubit circuits.

Following Qiskit’s design philosophy, the core of this package is written in Rust and exposed
through first-party Python bindings.

This is an alpha release: the API may change in response to feedback.  Please [open an issue](https://github.com/Qiskit/qiskit-bosons/issues/new/choose) to share yours.
