# MultisetB2QLayout

### *class* MultisetB2QLayout(spec, `*`, num_ancillas=0)

Maps a register of bosonic modes to the slots a [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) stores it in.

Bases: [`GenericPass`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.GenericPass)[[`DAGCircuit`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit), [`DAGCircuit`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit)]

A register of $N$ modes, truncated to at most $p$ bosons in total, is stored in
$p$ slots of $w = \lceil \log_2(N + 1) \rceil$ qubits each, so it is mapped to a qubit
register of [`MultisetSpec.total_width`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec.total_width) $= p \, w$ qubits. Unlike an occupation
encoding, no qubit belongs to any one mode: every slot can hold a boson of every mode.

Like [`OccupationB2QLayout`](qiskit_bosons.transpiler.passes.OccupationB2QLayout.html.md#qiskit_bosons.transpiler.passes.OccupationB2QLayout), this derives the registers from the circuit being transpiled,
so one pass manager serves circuits of different widths as long as [`spec`](#qiskit_bosons.transpiler.passes.MultisetB2QLayout.spec) leaves the
number of modes open.

#### NOTE
All modes share the slots and the one cutoff $p$ of the total boson number, so
reordering the modes with [`RelabelModes`](qiskit_bosons.transpiler.passes.RelabelModes.html.md#qiskit_bosons.transpiler.passes.RelabelModes) cannot attach a truncation to the wrong
mode, and this pass accepts a relabeled circuit.

### Ancillas

The native multiset synthesis plugins compute occupations and comparisons into helper qubits.
This layout reserves [`num_ancillas`](#qiskit_bosons.transpiler.passes.MultisetB2QLayout.num_ancillas) of them per register, right after the slots: qubits
[`MultisetSpec.total_width`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec.total_width) onward. Every plugin returns them to zero, so the plugins can
share them. A plugin that only maps operators leaves them idle, like any surplus qubit of a
register.

Initializing this transpiler pass can be done with the arguments listed below.

* **Parameters:**
  * **spec** ([*MultisetSpec*](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec)) – the [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) with the cutoff of the total boson number and the
    variant. A spec that fixes the number of modes only supports circuits whose
    registers have exactly that many modes.
  * **num_ancillas** ([*int*](https://docs.python.org/3/builtins/functions.html#int)) – the number of helper qubits reserved after the slots of every register.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `num_ancillas` is negative.

### Attributes

#### spec

The [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) this layout is derived from.

#### num_ancillas

The number of helper qubits reserved after the slots of every register.

### Methods

#### run(dag)

Runs this analysis pass.

* **Parameters:**
  **dag** ([*DAGCircuit*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit)) – the DAG circuit representation of a [`BosonicCircuit`](qiskit_bosons.circuit.BosonicCircuit.html.md#qiskit_bosons.circuit.BosonicCircuit).
* **Returns:**
  The unchanged input. But the `property_set` of this transpilation pipeline will
  be updated.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if a register has a different number of modes than [`spec`](#qiskit_bosons.transpiler.passes.MultisetB2QLayout.spec) covers.
* **Return type:**
  [*DAGCircuit*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit)

### Inherited Methods

#### execute(passmanager_ir, state, callback=None)

Execute optimization task for input Qiskit IR.

* **Parameters:**
  * **passmanager_ir** (*IR*) – Qiskit IR to optimize.
  * **state** ([*PassManagerState*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.PassManagerState)) – State associated with workflow execution by the pass manager itself.
  * **callback** ([*Callable*](https://docs.python.org/3/library/collections.abc.html#collections.abc.Callable) *[* *[*[*Task*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.Task) *,* *IR_OUT* *,* [*PropertySet*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.PropertySet) *,* [*float*](https://docs.python.org/3/builtins/functions.html#float) *,* [*int*](https://docs.python.org/3/builtins/functions.html#int) *]* *,* *None* *]*  *|* *None*) – A callback function which is called per execution of optimization task.
* **Returns:**
  Optimized Qiskit IR and state of the workflow.
* **Return type:**
  [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[*IR_OUT*, [*PassManagerState*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.PassManagerState)]

#### name()

Name of the pass.

* **Return type:**
  [str](https://docs.python.org/3/builtins/stdtypes.html#str)

#### update_status(state, run_state)

Update workflow status.

* **Parameters:**
  * **state** ([*PassManagerState*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.PassManagerState)) – Pass manager state to update.
  * **run_state** (*RunState*) – Completion status of current task.
* **Returns:**
  Updated pass manager state.
* **Return type:**
  [*PassManagerState*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.passmanager.PassManagerState)
