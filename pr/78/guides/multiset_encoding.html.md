```rst
```

<a id="multiset-encoding-explanation"></a>

# Encode bosons as multisets

An occupation encoding (see [Map operator representations](mappers.html.md#mappers-explanation)) truncates every mode on its own, so a
register of $N$ modes costs a number of qubits linear in $N$, however few bosons the
state holds. The **multiset encoding** truncates the *total* boson number instead <sup>[1](#id2)</sup>. A Fock state
with at most $p$ bosons is the multiset of the modes its bosons occupy, and that multiset is
stored in $p$ *slots*, each holding the label of one boson’s mode. A slot needs
$w = \lceil \log_2(N + 1) \rceil$ qubits, the slot width, so the register costs $p \, w$
qubits: logarithmic in $N$.

This guide shows how to store states in slots, which of the two variants of the encoding to use,
what the encoding costs in gates, and how to simulate dynamics with it and read the results.

## Store a Fock state in slots

A [`MultisetSpec`](../stubs/qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) holds the truncation $p$ (`max_total`) and
the variant. Like a [`LevelSpec`](../stubs/qiskit_bosons.mappers.LevelSpec.html.md#qiskit_bosons.mappers.LevelSpec), it can leave the number of modes
open, to be fixed by the register it is applied to, and
[`resolve()`](../stubs/qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec.resolve) fixes it by hand. Fifteen modes with at most two
bosons fit in eight qubits, where the `"gray"` occupation encoding at the same cutoff needs
thirty:

```pycon
>>> from qiskit_bosons.mappers import LevelSpec, MultisetSpec
>>> spec = MultisetSpec(2, "sorted").resolve(15)
>>> spec.slot_width, spec.total_width
(4, 8)
>>> LevelSpec(2, "gray").resolve(15).total_width
30
```

Mode $i$ is stored as the label $i + 1$, and the label $0$ marks an empty slot, so
the all-zero register is the vacuum. Within a slot, the label is little-endian, and slot $k$
occupies the qubits $k w$ to $(k + 1) w - 1$. A state with one boson in mode 3 and one
in mode 11 holds the labels 4 and 12:

```pycon
>>> occupations = [0] * 15
>>> occupations[3] = occupations[11] = 1
>>> spec.occupations_to_bitstring(occupations)
'11000100'
>>> spec.bitstring_to_occupations("11000100") == occupations
True
```

The bitstring is in Qiskit’s order, highest qubit first: slot 1 holds `1100` (label 12) and slot 0
holds `0100` (label 4).

## Choose a variant

The labels of a state can be arranged on the slots in two ways, and the
[`MultisetVariant`](../stubs/qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant) of the spec chooses between them. There is no
default, because the variants support different operators:

|                        | `"sorted"`                                                             | `"symmetrized"`                                            |
|------------------------|------------------------------------------------------------------------|------------------------------------------------------------|
| A Fock state is        | one bitstring, its labels in ascending order with the empty slots last | the symmetric superposition of all orderings of its labels |
| Supported operators    | all                                                                    | only those that conserve the boson number, in normal order |
| Terms of a mapped term | grow with the number of states of the truncation                       | do not depend on $N$                                       |
| Truncation             | exact for normal-ordered terms                                         | exact on every sector of up to $p$ bosons                  |

The sorted variant writes out the action of an operator state by state, so the mapped operator
grows with the number of states. The symmetrized variant reads the slots as particles in first
quantization: a one-body term becomes a sum over the $p$ slots, whatever the number of
modes. You can see the difference on one hopping term,
$b^\dagger_0 b_1 + b^\dagger_1 b_0$:

```pycon
>>> from qiskit_bosons.mappers.library import multiset_encoding
>>> from qiskit_bosons.operators import BosonOperator, ann, cre
>>> hopping = BosonOperator.from_dict({(cre(0), ann(1)): 1.0, (cre(1), ann(0)): 1.0})
>>> for num_modes in (3, 7, 15, 31):
...     counts = [
...         len(multiset_encoding(hopping, MultisetSpec(2, variant, num_modes=num_modes)))
...         for variant in ("sorted", "symmetrized")
...     ]
...     print(num_modes, counts)
3 [8, 4]
7 [16, 4]
15 [32, 4]
31 [64, 4]
```

The symmetrized variant refuses an operator that changes the boson number, since a first-quantized
sum never moves a particle into or out of the empty label:

```pycon
>>> creation = BosonOperator.from_dict({(cre(0),): 1.0})
>>> try:
...     multiset_encoding(creation, MultisetSpec(2, "symmetrized", num_modes=3))
... except ValueError as error:
...     print(error)
the symmetrized variant maps only operators that conserve the boson number; ...
```

Use the symmetrized variant for number-conserving dynamics, and the sorted one when the operator
changes the boson number or when you need a single bitstring per state.

#### CAUTION
The sorted variant is an exact reference rather than a scalable route to a circuit. A single
creation operator on 15 modes with $p = 6$ acts on 15,504 states, and each of its
transitions expands into Pauli strings over several slots; the API reference of
[`multiset_encoding()`](../stubs/qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding) explains why.

## Compare the cost with an occupation encoding

The multiset encoding trades gates for qubits. A mapped term acts on whole slots, and its projector
factors make each term’s evolution a multi-controlled rotation, which costs more `CX` gates than
a term of an occupation encoding. Qiskit synthesizes such a term directly, so its cost grows much
more slowly than its expansion into Pauli strings would suggest, but the multiset encoding still
needs more gates for the same step.

To compare the encodings, take a Bose-Hubbard chain with one group per bond and one for all on-site
terms, so that every group is Hermitian (see [Group operator terms: use the operator structure](grouping.html.md#grouping-explanation)):

```pycon
>>> from qiskit_bosons.circuit import BosonicCircuit
>>> from qiskit_bosons.circuit.library import Evolution, InitializeModes
>>>
>>> def bose_hubbard(num_sites, tunneling=1.0, interaction=2.0):
...     terms = {}
...     for site in range(num_sites - 1):
...         terms[(cre(site), ann(site + 1))] = -tunneling
...         terms[(cre(site + 1), ann(site))] = -tunneling
...     for site in range(num_sites):
...         terms[(cre(site), cre(site), ann(site), ann(site))] = 0.5 * interaction
...     operator = BosonOperator.from_dict(terms)
...     # one group per bond, and one for all on-site terms
...     operator.groups = [
...         min(mode for _, mode in actions) if len({m for _, m in actions}) == 2
...         else num_sites - 1
...         for actions, _ in operator.iter_terms()
...     ]
...     return operator
```

Lower one Lie-Trotter step of the chain with $p = 2$ through the preset pipelines of four
encodings, transpiled to `cx` and `u` gates, and count the qubits and the `CX` gates:

```pycon
>>> from qiskit_bosons.transpiler.presets import (
...     generate_preset_multiset_pass_manager,
...     generate_preset_occupation_pass_manager,
... )
>>> options = {"basis_gates": ["cx", "u"], "optimization_level": 1}
>>> pipelines = {
...     "multiset, symmetrized": generate_preset_multiset_pass_manager(
...         MultisetSpec(2, "symmetrized"), **options
...     ),
...     'occupation, "gray"': generate_preset_occupation_pass_manager(
...         LevelSpec(2, "gray"), **options
...     ),
...     'occupation, "unary_unprojected"': generate_preset_occupation_pass_manager(
...         LevelSpec(2, "unary_unprojected"), **options
...     ),
...     'occupation, "unary_projected"': generate_preset_occupation_pass_manager(
...         LevelSpec(2, "unary_projected"), **options
...     ),
... }
>>> sites = [2, 4, 8, 16, 32]
>>>
>>> def costs(pass_manager):
...     qubits, cx = [], []
...     for num_sites in sites:
...         step = BosonicCircuit(num_sites)
...         step.append(Evolution(num_sites, bose_hubbard(num_sites), time=0.1), step.modes)
...         lowered = pass_manager.run(step)
...         qubits.append(lowered.num_qubits)
...         cx.append(lowered.count_ops().get("cx", 0))
...     return qubits, cx
>>>
>>> results = {name: costs(pass_manager) for name, pass_manager in pipelines.items()}
>>> # at 32 sites, the multiset encoding needs the fewest qubits and the most CX gates
>>> min(results, key=lambda name: results[name][0][-1])
'multiset, symmetrized'
>>> max(results, key=lambda name: results[name][1][-1])
'multiset, symmetrized'
```

The exact counts depend on how Qiskit synthesizes the evolution gates, which changes between
releases, so the plot shows them rather than a table:

![Two log-log plots against the number of sites, from 2 to 32. On the left, the qubit count of the multiset encoding grows by one qubit per slot with every doubling, while the occupation encodings grow linearly, and the two unary variants need the same number of qubits. On the right, the CX count of the multiset encoding grows fastest. It lies above the Gray and unprojected unary encodings from 8 sites on, and above the projected unary encoding from 16 sites on.](_build/html/_markdown_build/plot_directive/guides/multiset_encoding-8.*)

The qubit count of the multiset encoding grows with $\log_2 N$, so the qubit saving grows
with the number of modes. So does the gate overhead: the `CX` count grows faster than under any of
the occupation encodings. The projected unary variant, whose terms carry projectors as those of the
multiset encoding do, needs the same qubits as the unprojected one but more `CX` gates, and the
multiset encoding overtakes it between 8 and 16 sites. The sorted variant costs more still, since
its terms grow with the number of states: for this chain it needs about ten times the `CX` gates
of the symmetrized variant at 16 sites. For a number-changing operator on few modes and a small
cutoff, the sorted variant can need fewer gates than an occupation encoding, but its cost grows
quickly with the cutoff.

Choose the multiset encoding when the number of qubits is the binding constraint, that is, for many
modes and few bosons.

## Simulate dynamics with the preset pipeline

[`generate_preset_multiset_pass_manager()`](../stubs/qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager.html.md#qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager) lowers a
[`BosonicCircuit`](../stubs/qiskit_bosons.circuit.BosonicCircuit.html.md#qiskit_bosons.circuit.BosonicCircuit) under a multiset encoding, like the occupation preset
does for a [`LevelSpec`](../stubs/qiskit_bosons.mappers.LevelSpec.html.md#qiskit_bosons.mappers.LevelSpec) (see [Transpile bosonic circuits](transpilation.html.md#transpilation-explanation)). The
layout, the state preparation and the mapper are all derived from the one spec. A spec without a
number of modes serves registers of any width.

Evolve one boson on each end of a chain of three sites:

```pycon
>>> circuit = BosonicCircuit(3)
>>> circuit.append(InitializeModes([1, 0, 1]), circuit.modes)
>>> for _ in range(4):
...     circuit.append(Evolution(3, bose_hubbard(3), time=0.1), circuit.modes)
>>> circuit = circuit.decompose()  # one factor per group and step
```

Lower the circuit with the symmetrized variant, with the `qubit` stage emptied so that every
group stays one exact [`PauliEvolutionGate`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.PauliEvolutionGate):

```pycon
>>> from qiskit.transpiler import PassManager
>>> spec = MultisetSpec(2, "symmetrized")
>>> pass_manager = generate_preset_multiset_pass_manager(spec)
>>> pass_manager.qubit = PassManager()
>>> lowered = pass_manager.run(circuit)
>>> lowered.num_qubits, dict(lowered.count_ops())
(4, {'PauliEvolution': 12, 'state_preparation': 1})
```

The initial state is not a single bitstring under this variant, so it is prepared with one exact
[`StatePreparation`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.StatePreparation). That gate costs a number of `CX` gates
exponential in the number of qubits, so
[`MultisetInitializeModesSynthesis`](../stubs/qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetInitializeModesSynthesis) refuses
registers wider than 12 qubits unless you raise its `max_qubits` argument. Under the sorted
variant, and for states whose slots all hold the same label (such as the vacuum), the preparation
is a layer of `X` gates.

To see what the pipeline builds, lower a single step and draw it:

```pycon
>>> one_step = BosonicCircuit(3)
>>> one_step.append(InitializeModes([1, 0, 1]), one_step.modes)
>>> one_step.append(Evolution(3, bose_hubbard(3), time=0.1), one_step.modes)
>>> one_step = one_step.decompose()
>>> pass_manager.run(one_step).draw("mpl", fold=-1)
<Figure size ... with 1 Axes>
```

![A circuit on four qubits: a StatePreparation gate followed by three Pauli evolution gates, one for each hopping bond and one for the on-site terms.](_build/html/_markdown_build/plot_directive/guides/multiset_encoding-11.*)

Each group is one evolution on the slots, and its Pauli terms show the first quantization at work.
Modes 0, 1 and 2 are the labels 1, 2 and 3, written `01`, `10` and `11` on the two qubits of
a slot. The bond between modes 0 and 1 swaps the labels 1 and 2, which flips both qubits of a
slot, so it becomes $X X + Y Y$ on each of the two slots. The bond between modes 1 and 2 only
flips the lower qubit of a slot whose upper qubit is set (`1` is the projector
$\lvert 1 \rangle\langle 1 \rvert$), and the on-site terms are projectors onto both slots
holding the same label. Under the sorted variant, the preparation is a layer of `X` gates, but
the same step needs larger evolutions:

```pycon
>>> sorted_pass_manager = generate_preset_multiset_pass_manager(MultisetSpec(2, "sorted"))
>>> sorted_pass_manager.qubit = PassManager()
>>> sorted_pass_manager.run(one_step).draw("mpl", fold=-1)
<Figure size ... with 1 Axes>
```

![A circuit on four qubits: three X gates followed by three Pauli evolution gates, whose generators hold more terms than under the symmetrized variant.](_build/html/_markdown_build/plot_directive/guides/multiset_encoding-12.*)

A move of one boson has to keep the labels sorted, so it depends on the label of the other slot,
and each bond becomes one term per label that the other slot can hold.

## Decode measured bitstrings

A measured bitstring decodes into the occupations of the modes with
[`bitstring_to_occupations()`](../stubs/qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec.bitstring_to_occupations). The number of modes decides
the slot width, so resolve the spec first. Under the symmetrized variant every ordering of the
labels stands for the same state:

```pycon
>>> resolved = spec.resolve(3)
>>> resolved.bitstring_to_occupations("0110"), resolved.bitstring_to_occupations("1001")
([1, 1, 0], [1, 1, 0])
```

Under the sorted variant, only the sorted ordering stands for a state, and the other one raises a
[`ValueError`](https://docs.python.org/3/builtins/exceptions.html#ValueError). Sample the final state and count the decoded Fock states, which are all of the
six states of two bosons on three modes:

```pycon
>>> from collections import Counter
>>> from qiskit.quantum_info import Statevector
>>> state = Statevector(lowered)
>>> state.seed(7)
>>> samples = state.sample_counts(1000)
>>> decoded = Counter()
>>> for bitstring, count in samples.items():
...     decoded[tuple(resolved.bitstring_to_occupations(bitstring))] += count
>>> sorted(decoded)
[(0, 0, 2), (0, 1, 1), (0, 2, 0), (1, 0, 1), (1, 1, 0), (2, 0, 0)]
```

Averaged over the exact probabilities, the decoded occupations give the site densities. They agree
with the same circuit lowered under the `"gray"` occupation encoding, since both encodings are
exact for two bosons:

```pycon
>>> import numpy as np
>>> from qiskit_bosons.transpiler.presets import generate_preset_occupation_pass_manager
>>> densities = sum(
...     probability * np.array(resolved.bitstring_to_occupations(bitstring))
...     for bitstring, probability in state.probabilities_dict().items()
... )
>>> np.round(densities, 4)
array([0.854 , 0.2866, 0.8593])
>>>
>>> occupation = generate_preset_occupation_pass_manager(LevelSpec(2, "gray"))
>>> occupation.qubit = PassManager()
>>> gray_state = Statevector(occupation.run(circuit))
>>> gray_level = {0b00: 0, 0b01: 1, 0b11: 2}  # the "gray" codewords of levels 0, 1 and 2
>>> gray_densities = sum(
...     abs(amplitude) ** 2 * np.array([gray_level.get((index >> (2 * mode)) & 0b11, 0)
...                                     for mode in range(3)])
...     for index, amplitude in enumerate(gray_state.data)
... )
>>> bool(np.allclose(densities, gray_densities))
True
```

The two registers hold the same physics on 4 and 6 qubits. On larger registers the qubit saving
grows, together with the gate overhead discussed earlier.

## Synthesize evolutions without Pauli terms

The gate overhead comes from the Pauli route: the mapper writes every term out on whole slots.
With `evolution_method="Multiset"`, the preset synthesizes every evolution with
[`MultisetEvolutionSynthesis`](../stubs/qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis) instead, which builds
it from reversible circuits. These count the occupations of the modes a group acts on into ancilla
registers and load the evolution from the counts. The preset reserves the ancillas after the slots,
and with them it also prepares symmetrized states with a recursion instead of a
[`StatePreparation`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.circuit.library.StatePreparation). Lower the same circuit:

```pycon
>>> native = generate_preset_multiset_pass_manager(spec, evolution_method="Multiset")
>>> native.qubit = PassManager()
>>> native_lowered = native.run(circuit)
>>> native_lowered.num_qubits, "PauliEvolution" in native_lowered.count_ops()
(13, False)
```

The ancillas end in zero, so the slots hold the same state as before:

```pycon
>>> native_state = Statevector(native_lowered).data
>>> bool(np.allclose(native_state[: 2**4], state.data))
True
>>> bool(np.allclose(native_state[2**4 :], 0))
True
```

The plugin supports groups that are diagonal in the Fock basis, such as the on-site interaction,
and groups of one word and its adjoint, such as a hopping bond. Under the symmetrized variant, the
word must move a single boson, and a hopping bond becomes exactly one two-level rotation per slot,
whose cost does not depend on $N$. Under the sorted variant, any word works, but a word that
can act twice within the truncation is split into two parts, which adds an error of order
$t^2$ per step that vanishes as the number of steps grows. The plugin raises a
[`NotImplementedError`](https://docs.python.org/3/builtins/exceptions.html#NotImplementedError) for any other group, and a [`ValueError`](https://docs.python.org/3/builtins/exceptions.html#ValueError) for an operator that is
not in normal order.

The native route costs ancillas. To see where it pays off, add it to the comparison of the
Bose-Hubbard step from earlier:

```pycon
>>> pipelines["multiset, symmetrized, native"] = generate_preset_multiset_pass_manager(
...     MultisetSpec(2, "symmetrized"), evolution_method="Multiset", **options
... )
>>> results = {name: costs(pass_manager) for name, pass_manager in pipelines.items()}
>>> # at 32 sites, the native route needs fewer CX gates than the Pauli route
>>> native_cx = results["multiset, symmetrized, native"][1][-1]
>>> bool(native_cx < results["multiset, symmetrized"][1][-1])
True
```

![The two log-log plots of the earlier cost comparison, with the native route added. The native route needs a constant number of ancillas more than the Pauli route, and fewer CX gates from 8 sites on, about as many as the unprojected unary encoding, fewer than the projected unary encoding and more than the Gray encoding.](_build/html/_markdown_build/plot_directive/guides/multiset_encoding-19.*)

The native route needs a fixed number of ancillas on top of the slots, and from about 8 sites on
fewer `CX` gates than the Pauli route, a saving that grows with the number of modes. It needs
fewer gates than the `"unary_projected"` occupation encoding and comes close to the
`"unary_unprojected"` one, but the `"gray"` encoding stays cheaper in gates, so the multiset
encoding remains the choice when qubits, not gates, are the binding constraint.

## Next steps

- Read [Map operator representations](mappers.html.md#mappers-explanation) for the occupation encodings that this guide compares against.
- See [Transpile bosonic circuits](transpilation.html.md#transpilation-explanation) for the stages of a preset pipeline and how to replace them.
- Consult the API reference of [`MultisetSpec`](../stubs/qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec),
  [`multiset_encoding()`](../stubs/qiskit_bosons.mappers.library.multiset_encoding.html.md#qiskit_bosons.mappers.library.multiset_encoding),
  [`generate_preset_multiset_pass_manager()`](../stubs/qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager.html.md#qiskit_bosons.transpiler.presets.generate_preset_multiset_pass_manager) and
  [`MultisetEvolutionSynthesis`](../stubs/qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis.html.md#qiskit_bosons.transpiler.passes.synthesis.MultisetEvolutionSynthesis).

* <a id='id2'>**[1]**</a> S. Bravyi, A. Byrne, M. Zayats, and S. Zhuk, Quantum algorithms for stochastic nonlinear differential equations (2026), [arXiv:2606.08349](https://arxiv.org/abs/2606.08349), Sec. 8.1.
