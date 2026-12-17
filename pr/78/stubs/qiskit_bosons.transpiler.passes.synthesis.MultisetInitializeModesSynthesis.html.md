# MultisetInitializeModesSynthesis

### *class* MultisetInitializeModesSynthesis(spec, `*`, max_qubits=12, method='auto')

A [`B2QSynthesisPlugin`](qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin.html.md#qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin) for transpiling [`InitializeModes`](qiskit_bosons.circuit.library.InitializeModes.html.md#qiskit_bosons.circuit.library.InitializeModes) into multiset slots.

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Prepares the Fock state that the gate declares on the slots of a [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec):

- Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED) a Fock state is a single bitstring, the labels of its
  bosons in ascending order with the empty slots last, so this is a layer of
  [`XGate`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.XGate) on the qubits that bitstring sets.
- Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) a Fock state is the symmetric superposition of all
  distinct orderings of its labels, the empty ones included. Unless all slots hold the same label
  (the vacuum, or all $p$ bosons in one mode), which is again a single bitstring, the
  plugin prepares that superposition in one of two exact ways, chosen by [`method`](#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.method):
  - `"recursion"` prepares the slots one after the other, each with the distribution of the
    labels that remain, as for a qudit Dicke state. The remaining counts are kept in ancilla
    registers as suffix sums, so each slot needs one rotation per distinct label, uniformly
    controlled on two count registers ($O(p^2)$ values). The ancillas are the ones the
    layout reserves after the slots (see [`MultisetB2QLayout`](qiskit_bosons.transpiler.passes.MultisetB2QLayout.html.md#qiskit_bosons.transpiler.passes.MultisetB2QLayout)), at most
    $(p - 1) \lceil \log_2(p + 1) \rceil + 1$ of them, and they end in zero.
  - `"state_preparation"` uses one Qiskit [`StatePreparation`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.StatePreparation)
    on all qubits of the slots and needs no ancilla. Synthesizing that gate costs a number of
    `CX` gates exponential in the number of qubits (about 4,000 at 12 qubits, 65,000 at 16),
    so it is limited to [`max_qubits`](#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.max_qubits) qubits. It serves as a reference for small
    registers.

  The default, `"auto"`, uses the recursion when the register has enough ancillas, and the
  `StatePreparation` otherwise.

#### WARNING
This plugin makes the following assumptions, none of which it verifies:

- **The qubits start in the all-zero state, and the gate is the only** [`InitializeModes`](qiskit_bosons.circuit.library.InitializeModes.html.md#qiskit_bosons.circuit.library.InitializeModes)
  **gate on its register.** The state of a multiset encoding is not a product over the modes,
  so one gate prepares the whole register: the modes of the register that the gate does not
  act on are prepared empty. A second gate on the same register acts on qubits that are no
  longer all zero and leaves the register in a state that is not the declared one.
- **The** [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) **is the one used by the layout and the mapper.** The
  preset builds all three from one spec.

Initializing this plugin can be done with the arguments listed below.

* **Parameters:**
  * **spec** ([*MultisetSpec*](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec)) – the [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) with which the rest of the pipeline encodes its
    registers. It must be the same spec as the layout and the mapper use.
  * **max_qubits** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – the largest number of slot qubits on which a symmetrized state is prepared
    with an exact [`StatePreparation`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.StatePreparation). It has no effect
    under the sorted variant.
  * **method** ([*str*](https://docs.python.org/3/builtins/stdtypes.html#str)) – how a symmetrized state is prepared: `"recursion"`,
    `"state_preparation"` or `"auto"`. It has no effect under the sorted variant.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `method` is not one of the names above.

### Attributes

#### spec

The [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) placing the bosons of a register onto slots.

#### max_qubits

The largest number of slot qubits on which a symmetrized state is prepared exactly.

#### method

`"recursion"`, `"state_preparation"` or
`"auto"`.

* **Type:**
  How a symmetrized state is prepared

### Methods

#### run(in_node, out_dag, `*`, b2q_layout)

Runs this transpilation plugin.

* **Parameters:**
  * **in_node** ([*DAGOpNode*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGOpNode)) – the input boson-based circuit instruction. When this plugin gets called, the
    `in_node.op` attribute must be of type [`InitializeModes`](qiskit_bosons.circuit.library.InitializeModes.html.md#qiskit_bosons.circuit.library.InitializeModes).
  * **out_dag** ([*DAGCircuit*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit)) – the output qubit-based circuit.
  * **b2q_layout** ([*dict*](https://docs.python.org/3/builtins/stdtypes.html#dict) *[*[*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *,* [*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *]*) – the global transpilation [`B2QLayout`](qiskit_bosons.transpiler.B2QLayout.html.md#qiskit_bosons.transpiler.B2QLayout)
    setting.
* **Return type:**
  None

#### SEE ALSO
The documentation of [`B2QSynthesisPlugin`](qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin.html.md#qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin) for more detailed explanations of the
arguments.

* **Raises:**
  * [**NotImplementedError**](https://docs.python.org/3/builtins/exceptions.html#NotImplementedError) – when `in_node` acts on bosonic modes that are spread across
        multiple [`BosonicRegister`](qiskit_bosons.circuit.BosonicRegister.html.md#qiskit_bosons.circuit.BosonicRegister) instances.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the gate declares more bosons than [`spec`](#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.spec) keeps, if the register
        has a different number of modes than [`spec`](#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.spec) covers or fewer qubits than it
        needs, if the recursion needs more ancillas than the register has, or if the
        `StatePreparation` needs more than [`max_qubits`](#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.max_qubits) qubits.
* **Parameters:**
  * **in_node** ([*DAGOpNode*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGOpNode))
  * **out_dag** ([*DAGCircuit*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit))
  * **b2q_layout** ([*dict*](https://docs.python.org/3/builtins/stdtypes.html#dict) *[*[*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *,* [*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *]*)
* **Return type:**
  None
