# MultisetEvolutionSynthesis

### *class* MultisetEvolutionSynthesis(spec)

A [`B2QSynthesisPlugin`](qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin.html.md#qiskit_bosons.transpiler.passes.synthesis.B2QSynthesisPlugin) for transpiling [`Evolution`](qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution) under a multiset encoding.

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Unlike [`MapperFnEvolutionSynthesis`](qiskit_bosons.transpiler.passes.synthesis.MapperFnEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MapperFnEvolutionSynthesis), this plugin never maps the operator to Pauli
terms. It builds the evolution directly from reversible circuits on the slots, which compute
the occupations of the modes a term acts on into counter registers and load the evolution
from them. It applies to both variants of the encoding, and supports the following groups:

- **Diagonal groups**, whose terms leave every occupation unchanged, such as $n_i$,
  $n_i n_j$ or the on-site interaction $n_i (n_i - 1)$. The terms are grouped by
  the modes they act on, and a term whose modes all belong to a larger set joins that set, so
  that $n_i$ and $n_i n_j$ count mode $i$ once. For each set of modes, the
  plugin counts their occupations, applies the phase $e^{-i t f(n)}$ of the group’s
  diagonal $f$ as a Walsh series over the counters, and uncounts them. This is exact.
- **A word and its adjoint**, $c X + c^* X^\dagger$ for a normal-ordered word $X$
  that changes some occupation, such as a hopping term or $b^\dagger_j b^\dagger_l b_i$.
  - Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED), a Fock state is one bitstring, and $X$ maps
    it to at most one other, $X \lvert m \rangle = \alpha(m) \lvert \tau(m) \rangle$.
    Of the two words, the plugin takes for $X$ the one that does not lower the total
    boson number. It flags the states $\tau(m)$ in a branch qubit, moves them back to
    $m$ by removing and inserting labels in the sorted slots, rotates the branch qubit
    by $t \lvert c \rvert \alpha(m)$ (loaded from the counters), and undoes the first
    two steps.

    That is exact if the links $m \to \tau(m)$ are disjoint pairs. A word that can act
    twice within the truncation (a hopping term with $p \geq 2$, for example) forms
    chains of three or more states instead. The plugin then splits the links into two
    classes by the parity $\lfloor n_i / \lvert \delta_i \rvert \rfloor \bmod 2$, where
    $n_i$ is the lower of the two occupations on the link of a mode $i$ whose
    occupation the word changes by $\delta_i$. It alternates along every chain, so each
    class consists of disjoint pairs, and it is the same for $X$ and for
    $X^\dagger$, so the result does not depend on which of them the group holds first.
    The class with even parity is applied first. The evolution becomes
    the product of the two classes’ evolutions, one step of a first-order product formula:
    its error is of order $t^2$, so over $r$ repetitions of an evolution of
    total time $T$ it is of order $T^2 / r$ and vanishes as $r$ grows.
  - Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), a one-body word $b^\dagger_c b_a$ acts on
    every slot on its own, and the slot terms commute, so the evolution is exactly one
    two-level rotation between the labels of $a$ and $c$ per slot. Words that
    move two or more bosons are not supported.

The operator must be in normal order, with every creation operator to the left of every
annihilation operator; the plugin raises an error rather than reorder it. Bring it into that
form with [`normal_ordered()`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.normal_ordered). The plugin then applies its untruncated
action within the truncation of $p$ bosons, which is what [`multiset_encoding()`](qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding) maps
it to.

The groups of an operator (see [`BosonOperator.groups`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.groups)) are synthesized one after the
other, as one step of a product formula; an operator without groups is one group.

### Ancillas

The counters are ancillas that the layout reserves after the slots (see
[`MultisetB2QLayout`](qiskit_bosons.transpiler.passes.MultisetB2QLayout.html.md#qiskit_bosons.transpiler.passes.MultisetB2QLayout)): $\lceil \log_2(p + 1) \rceil$ qubits per mode a term acts
on. A word and its adjoint under the sorted variant need two more (a flag for the insertions
and the branch qubit), and one more if the word changes the total boson number by
$\delta$ and does not act on every mode of the register: a bit that records whether the
slot $p - \lvert \delta \rvert$ is empty, so whether a state has room for
$\lvert \delta \rvert$ more bosons. A word on every mode reads that from the counters. A
two-level rotation under the symmetrized variant needs one flag. All of them end in zero.

The angles of a rotation are loaded either as a Walsh series over the counters or by a lookup
over the occupations within the truncation, whichever is estimated to need fewer `CX`
gates.

Initializing this plugin can be done with the arguments listed below.

* **Parameters:**
  **spec** ([*MultisetSpec*](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec)) – the [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) with which the rest of the pipeline encodes its
  registers. It must be the same spec as the layout uses.

### Attributes

#### spec

The [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) placing the bosons of a register onto slots.

### Methods

#### run(in_node, out_dag, `*`, b2q_layout)

Runs this transpilation plugin.

* **Parameters:**
  * **in_node** ([*DAGOpNode*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGOpNode)) – the input boson-based circuit instruction. When this plugin gets called, the
    `in_node.op` attribute must be of type [`Evolution`](qiskit_bosons.circuit.library.Evolution.html.md#qiskit_bosons.circuit.library.Evolution).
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
        multiple [`BosonicRegister`](qiskit_bosons.circuit.BosonicRegister.html.md#qiskit_bosons.circuit.BosonicRegister) instances, or when a group
        has a shape this plugin does not support.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if a group is not Hermitian, if the register has fewer qubits than the
        slots need, or if it has fewer ancillas than a group needs.
* **Parameters:**
  * **in_node** ([*DAGOpNode*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGOpNode))
  * **out_dag** ([*DAGCircuit*](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.dagcircuit.DAGCircuit))
  * **b2q_layout** ([*dict*](https://docs.python.org/3/builtins/stdtypes.html#dict) *[*[*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *,* [*QuantumRegister*](https://quantum.cloud.ibm.com/docs/api/qiskit/circuit#qiskit.circuit.QuantumRegister) *]*)
* **Return type:**
  None
