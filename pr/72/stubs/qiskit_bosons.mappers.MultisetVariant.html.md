# MultisetVariant

### *class* MultisetVariant

How the labels of a Fock state are arranged on the slots of a multiset-encoded register.

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Both variants store a state with at most $p$ bosons in $p$ slots, each holding the
label of the mode of one boson (see [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec)). They share the slots, the labels and
the qubit count, and differ in which states of the slots stand for a Fock state.

| Variant                                                      | A Fock state is                                                                                               | Operators                                         |
|--------------------------------------------------------------|---------------------------------------------------------------------------------------------------------------|---------------------------------------------------|
| [`SORTED`](#qiskit_bosons.mappers.MultisetVariant.SORTED)      | the one bitstring with the labels in ascending order and the empty slots last                                 | any, including those that change the boson number |
| [`SYMMETRIZED`](#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) | the normalized symmetric superposition of all orderings of its labels over the slots<br/>(first quantization) | those that conserve the boson number              |

Every function that takes a variant also accepts its string name, which is what `str()`
returns: `"sorted"` or `"symmetrized"`. [`from_name()`](#qiskit_bosons.mappers.MultisetVariant.from_name) is the inverse:

```pycon
>>> from qiskit_bosons.mappers import MultisetVariant
>>> str(MultisetVariant.SORTED)
'sorted'
>>> MultisetVariant.from_name("symmetrized")
MultisetVariant.SYMMETRIZED
```

A name that is not recognized raises a [`ValueError`](https://docs.python.org/3/builtins/exceptions.html#ValueError).

### Attributes

#### SORTED *= MultisetVariant.SORTED*

The labels in ascending order, with the empty slots last.

Each Fock state is exactly one bitstring of the slots: the labels of its bosons, sorted. For
example, $\lvert 0, 2, 0, 1 \rangle$ of four modes in four slots is the labels
$(2, 2, 4, 0)$. So a state is prepared with $X$ gates and a sample decodes to one
state. Every other bitstring, with unsorted labels, a label beyond the last mode or an empty
slot before an occupied one, stands for no state.

Operators of every kind can be mapped, including those that change the boson number. Moving
one boson can change the labels of several slots at once, though, since inserting a label
shifts every label after it, so an operator maps to terms over whole groups of slots.

#### SYMMETRIZED *= MultisetVariant.SYMMETRIZED*

The symmetric superposition of all orderings of the labels over the slots.

A Fock state with $T$ bosons is the normalized symmetric superposition of all
orderings of its $T$ labels and $p - T$ empty labels. This is first
quantization: the $p$ slots are particles, each in one of $N + 1$
single-particle states, the $N$ modes and the empty label. The empty label is a
reservoir for the bosons that are in no mode, so every Fock state, the vacuum included, has
all $p$ particles.

An operator that conserves the boson number moves particles between modes, one slot at a
time, so it maps to far fewer terms than under [`SORTED`](#qiskit_bosons.mappers.MultisetVariant.SORTED), however many modes there are.
An operator that changes the boson number would have to move particles into or out of the
reservoir, which no such sum over slots does, so it cannot be mapped.

Only the symmetric states of the slots stand for Fock states, and every ordering of the
labels in a sample stands for the same one. A mapped operator maps the symmetric states to
each other; on the other states of the slots, it has no bosonic meaning.

### Methods

#### *static* from_name(name)

Returns the variant with the given string name.

* **Parameters:**
  **name** – `"sorted"` or `"symmetrized"`.
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `name` is not a recognized name.
