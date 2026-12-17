# MultisetSpec

### *class* MultisetSpec(max_total, variant, num_modes=None)

The truncation of a register of bosonic modes to a total boson number, stored as a multiset.

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

The occupation encoding of a [`LevelSpec`](qiskit_bosons.mappers.LevelSpec.html.md#qiskit_bosons.mappers.LevelSpec) truncates every mode on its own, so a register
of $N$ modes costs qubits linear in $N$. A multiset spec truncates the total boson
number instead, to at most $p$ = `max_total`. A Fock state is then the multiset of its
occupied modes, and that multiset is stored in $p$ slots, each holding the label of the
mode of one boson in $w = \lceil \log_2(N + 1) \rceil$ qubits, the slot width. That is
$p \, w$ qubits in total, logarithmic in $N$, which pays off when there are many
modes and few bosons.

### Conventions

- Mode $i$ is stored as the label $i + 1$, and the label $0$ marks an empty
  slot. A state with fewer than $p$ bosons leaves some slots empty, and the vacuum leaves
  all of them empty, so the all-zero register is the vacuum. Each slot has to tell the
  $N$ modes and “empty” apart, hence the $N + 1$ in the slot width.
- Within a slot, the label is stored in binary and little-endian: qubit $q$ of the slot is
  bit $q$ of the label.
- Slot $k$ occupies the qubits $k w$ to $(k + 1) w - 1$, so slot 0 sits on the
  lowest qubits. Surplus qubits of a wider register are idle and sit at the end.
- Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED) the labels are in ascending order, with the empty slots
  last. Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) a state is the symmetric superposition of all
  orderings of its labels.

For example, $\lvert 0, 2, 0, 1 \rangle$ of four modes holds two bosons in mode 1 and one
in mode 3, the multiset $\{1, 1, 3\}$. With $p = 4$ slots that is the labels
$(2, 2, 4, 0)$, each in $w = 3$ qubits:

```pycon
>>> from qiskit_bosons.mappers import MultisetSpec
>>> spec = MultisetSpec(4, "sorted", num_modes=4)
>>> spec.slot_width, spec.total_width
(3, 12)
>>> spec.occupations_to_bitstring([0, 2, 0, 1])
'000100010010'
>>> spec.bitstring_to_occupations("000100010010")
[0, 2, 0, 1]
>>> spec.occupations_to_bitstring([0, 0, 0, 0])
'000000000000'
```

The bitstring is in Qiskit’s order, with the highest qubit first: from the left, slot 3 holds
`000` (empty), slot 2 holds `100` (label 4), and slots 1 and 0 hold `010` (label 2).

### Truncation

There is deliberately **no default** for `max_total`: truncation is a physical modeling
decision, and the cutoff must bound the total boson number reachable under the operator being
simulated, not merely that of the initial state. An operator that conserves the boson number
never leaves the sector of its initial state, so a cutoff of its initial boson number suffices
if the operator is in normal order. A term in another order, such as $b b^\dagger$, passes
through more bosons on its way than either state it connects holds, and is truncated there.

The number of modes may be left open (`None`), in which case it is fixed by whatever the spec
is applied to, like a [`LevelSpec`](qiskit_bosons.mappers.LevelSpec.html.md#qiskit_bosons.mappers.LevelSpec) built from a single cutoff. It decides the slot width,
so the properties and methods that depend on it raise until [`resolve()`](#qiskit_bosons.mappers.MultisetSpec.resolve) fixes it.

* **Parameters:**
  * **max_total** – the largest total boson number $p$, which is the number of slots.
  * **variant** – how the labels of a state are arranged on the slots, either a
    [`MultisetVariant`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant) or its string name. There is no default, since the variants
    support different operators.
  * **num_modes** – the number of modes $N$, or `None` to leave it open.
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `max_total` or `num_modes` is zero.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the register would exceed the number of qubits that can be addressed.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `variant` is a string that is not a recognized name.
  * [**TypeError**](https://docs.python.org/3/builtins/exceptions.html#TypeError) – if `variant` is neither a [`MultisetVariant`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant) nor a string.

### Attributes

#### max_total

The largest total boson number, which is the number of slots.

#### num_modes

The number of modes this spec covers, or `None` if it leaves that open.

#### slot_width

The number of qubits of one slot, $\lceil \log_2(N + 1) \rceil$ for $N$ modes.

* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the number of modes is open. Use [`resolve()`](#qiskit_bosons.mappers.MultisetSpec.resolve) to fix it first.

#### total_width

The number of qubits all slots together occupy, [`max_total`](#qiskit_bosons.mappers.MultisetSpec.max_total) times [`slot_width`](#qiskit_bosons.mappers.MultisetSpec.slot_width).

* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the number of modes is open. Use [`resolve()`](#qiskit_bosons.mappers.MultisetSpec.resolve) to fix it first.

#### variant

The [`MultisetVariant`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant) of this spec.

### Methods

#### bitstring_to_occupations(bitstring)

Returns the Fock state that a bitstring of the slots stands for.

This decodes a measurement of the slots. Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), every
ordering of the labels stands for the same state, so the labels are only counted:

```pycon
>>> from qiskit_bosons.mappers import MultisetSpec
>>> spec = MultisetSpec(2, "symmetrized", num_modes=3)
>>> spec.bitstring_to_occupations("0110"), spec.bitstring_to_occupations("1001")
([1, 1, 0], [1, 1, 0])
```

Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED) only the sorted ordering stands for a state, so the
second bitstring above would raise an error there.

* **Parameters:**
  **bitstring** – the state of the [`total_width`](#qiskit_bosons.mappers.MultisetSpec.total_width) qubits of the slots, as a string of
  `0` and `1` in Qiskit’s order, with the highest qubit first. When the slots are
  part of a wider register, pass only their part of the bitstring.
* **Returns:**
  The number of bosons in every mode.
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the number of modes is open.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `bitstring` does not have one character `0` or `1` per qubit of the
        slots.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if a slot holds a label beyond the last mode.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED), if the labels are not sorted.

#### occupations_to_bitstring(occupations)

Returns the bitstring that stores a Fock state under the sorted variant.

* **Parameters:**
  **occupations** – the number of bosons in every mode, one entry per mode.
* **Returns:**
  The state of the [`total_width`](#qiskit_bosons.mappers.MultisetSpec.total_width) qubits of the slots, as a string of `0` and
  `1` in Qiskit’s order, with the highest qubit first.
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the number of modes is open.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `occupations` does not have one entry per mode.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the state holds more than [`max_total`](#qiskit_bosons.mappers.MultisetSpec.max_total) bosons.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the variant is [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), under which a Fock
        state is a superposition of bitstrings and not a single one.

#### resolve(num_modes)

Returns this spec applied to exactly `num_modes` modes.

```pycon
>>> from qiskit_bosons.mappers import MultisetSpec
>>> MultisetSpec(4, "sorted").resolve(64).total_width
28
```

* **Parameters:**
  **num_modes** – the number of modes.
* **Returns:**
  A spec that covers `num_modes` modes.
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if the spec already covers a different number of modes.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `num_modes` is zero.
