# generate_preset_multiset_pass_manager

### generate_preset_multiset_pass_manager(spec, `*`, evolution_method='MapperFn', num_ancillas=None, \*\*kwargs)

Generates a preset transpiler pipeline for a multiset encoding, from a [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec).

The pipeline has the stages of [`generate_preset_occupation_pass_manager()`](qiskit_bosons.transpiler.presets.generate_preset_occupation_pass_manager.html.md#qiskit_bosons.transpiler.presets.generate_preset_occupation_pass_manager), with the
layout, the state preparation and the operator mapping all derived from the one `spec`:
[`MultisetB2QLayout`](qiskit_bosons.transpiler.passes.MultisetB2QLayout.html.md#qiskit_bosons.transpiler.passes.MultisetB2QLayout), [`MultisetInitializeModesSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis) and
[`multiset_encoding()`](qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding).

The two variants serve different purposes:

- Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), every term of an operator maps to a number of
  terms that does not grow with the number of modes. The mapper refuses operators that change
  the boson number, and preparing a superposition of Fock states is limited to small registers
  (see [`MultisetInitializeModesSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis)).
- Under either variant the encoding trades gates for qubits. A mapped term acts on whole slots,
  so its evolution is a multi-controlled rotation, which costs more `CX` gates than a term of
  an occupation encoding, an overhead that grows with the number of modes, as does the saving
  in qubits. Choose this pipeline when the number of qubits is the binding constraint. The
  guide [Encode bosons as multisets](../guides/multiset_encoding.html.md#multiset-encoding-explanation) compares the costs.
- Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED), the mapped operators grow with the number of states of
  the truncation (see [`multiset_encoding()`](qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding)), so the pipeline is an exact reference for
  small registers rather than a scalable route to a circuit.

The `evolution_method` names the plugin that synthesizes every [`Evolution`](qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution):

- `"MapperFn"` (the default) maps the operator to Pauli terms with
  [`multiset_encoding()`](qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding) (see [`MapperFnEvolutionSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MapperFnEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MapperFnEvolutionSynthesis)).
- `"Multiset"` maps no operator to Pauli terms. [`MultisetEvolutionSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis) builds
  the evolution from reversible circuits on the slots, and the pipeline reserves the ancillas
  that this plugin and the recursive state preparation of
  [`MultisetInitializeModesSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis) need. A group that this plugin does not support
  raises an error that names `Evolution.MapperFn` as the remedy.
- Any other name selects the plugin registered as `Evolution.<name>`, constructed with the
  `spec`.

#### NOTE
A spec that leaves the number of modes open serves circuits of any width, and the slot width
follows from each register’s number of modes. A spec that fixes it only supports registers
with exactly that many modes.

* **Parameters:**
  * **spec** ([*MultisetSpec*](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec)) – the [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) with the cutoff of the total boson number and the variant.
  * **evolution_method** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – the name of the `Evolution` synthesis plugin, `"MapperFn"` or
    `"Multiset"` among the built-in ones.
  * **num_ancillas** ([*int*](https://docs.python.org/3/builtins/functions.html#int) *|* *None*) – the number of helper qubits that the layout reserves after the slots of every
    register (see [`MultisetB2QLayout`](qiskit_bosons.transpiler.passes.MultisetB2QLayout.html.md#qiskit_bosons.transpiler.passes.MultisetB2QLayout)). By default, with `"Multiset"`, enough for
    the state preparation and for every term that acts on up to three modes, and none
    otherwise.
  * **kwargs** – any additional keyword arguments are forwarded to
    [`generate_preset_pass_manager()`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.transpiler.generate_preset_pass_manager) whose output is used
    for the `qubit` stage. Without any, that stage uses Qiskit’s defaults.
* **Returns:**
  The preset staged boson-to-qubit transpiler pipeline.
* **Return type:**
  [*MultiStagePassManager*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.MultiStagePassManager)
