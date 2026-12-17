# multiset_encoding

### multiset_encoding(op, spec, num_qubits=None)

Map a [`BosonOperator`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator) to a [`SparseObservable`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.quantum_info.SparseObservable) in the
multiset encoding.

* **Parameters:**
  * **op** – the bosonic operator to map.
  * **spec** – the [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) with the largest total boson number and the variant. There
    is deliberately **no default** cutoff; see [Truncation](#multiset-truncation) below.
  * **num_qubits** – the number of qubits of the result. This may exceed what the slots need, in which
    case the surplus qubits are idle and sit at the end. If omitted (`None`), the result
    has exactly as many qubits as the slots need.
* **Returns:**
  The mapped qubit operator. Duplicate terms are merged as the result is assembled, with a
  tolerance of $10^{-15}$ relative to the largest coefficient, so the result is typically
  already simplified. It is not guaranteed to be in any particular order, nor to be free of
  terms below that tolerance. Call
  [`simplify()`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.quantum_info.SparseObservable#simplify) if you need the canonical form. This
  does not affect the operator that the result represents.
* **Raises:**
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `spec` fixes its number of modes and `op` acts on a mode beyond the last.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `num_qubits` is smaller than the register the slots need.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `spec` uses [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) and `op` is not in
        normal order.
  * [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – if `spec` uses [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) and `op` does not
        conserve the boson number.

### Definition

The multiset encoding truncates the total boson number to at most $p$ and stores a Fock
state as the labels of the modes of its bosons, one per slot; [`MultisetSpec`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec) describes
the conventions. A spec that leaves its number of modes open is applied to the
[`min_num_modes()`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.min_num_modes) modes of the operator, which decides the slot width; one
that fixes it keeps all of its modes.

Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED), every Fock state with at most $p$ bosons is a
single bitstring (see the variant for the details). A product of ladder operators maps such a
state to a multiple of one other state, or to zero, so the mapper lists the states that a term
does not annihilate and writes the term as one matrix element for each of them.

For example, with two modes and $p = 2$, the hop $b^\dagger_1 b_0$ moves a boson
from mode 0 to mode 1. It annihilates every state without a boson in mode 0, which leaves three
matrix elements (mode $i$ is the label $i + 1$, and 0 is an empty slot):

| From                  | Labels   | To                    | Labels   | Amplitude   |
|-----------------------|----------|-----------------------|----------|-------------|
| $\lvert 1, 0 \rangle$ | (1, 0)   | $\lvert 0, 1 \rangle$ | (2, 0)   | $1$         |
| $\lvert 1, 1 \rangle$ | (1, 2)   | $\lvert 0, 2 \rangle$ | (2, 2)   | $\sqrt{2}$  |
| $\lvert 2, 0 \rangle$ | (1, 1)   | $\lvert 1, 1 \rangle$ | (1, 2)   | $\sqrt{2}$  |

So the term maps to

$$
b^\dagger_1 b_0 \mapsto \lvert 0, 1 \rangle\langle 1, 0 \rvert
    + \sqrt{2} \, \lvert 0, 2 \rangle\langle 1, 1 \rvert
    + \sqrt{2} \, \lvert 1, 1 \rangle\langle 2, 0 \rvert \, ,
$$

with every state written out as the bitstring of its labels. Each matrix element is a product
over the slots, and each slot either keeps its label or changes it: in the last row, slot 0
keeps the label 1 and slot 1 changes from 1 to 2. On the qubits, a bit that stays the same
becomes a projector, $\lvert 0 \rangle\langle 0 \rvert$ or
$\lvert 1 \rangle\langle 1 \rvert$, and a bit that flips becomes a transfer
$(X \pm iY)/2$. A bitstring that is not a state appears in no matrix element, so the
mapped operator is exactly zero on it and never leaves the code space.

That is also its cost. A term has one matrix element per state it does not annihilate, and
$N$ modes with at most $p$ bosons have $\binom{N + p}{p}$ states. Moving one
boson can also change the labels of several slots at once, since inserting a label shifts every
label after it, and each flipped bit expands into two Pauli terms, so a matrix element that
flips $f$ qubits costs $2^f$ of them. The qubit count is logarithmic in $N$,
but the number of terms is not, and this is a property of the encoding, not of the mapper. Under
the sorted variant this mapper is therefore an exact reference: for registers whose number of
states is manageable, and for checking circuits that act on the sorted register directly.
Trotterizing its output does not scale to large registers. For number-conserving operators, the
symmetrized variant below maps every term to a number of terms that does not depend on
$N$. The guide [Encode bosons as multisets](../guides/multiset_encoding.html.md#multiset-encoding-explanation) compares how the cost grows with that
of the occupation encodings.

Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), the slots are particles in first quantization (see
the variant for the details). On the symmetric subspace, a term in normal order that conserves
the boson number takes its familiar first-quantized form,

$$
b^\dagger_{c_1} \cdots b^\dagger_{c_r} b_{a_1} \cdots b_{a_r}
= \sum_{k_1, \ldots, k_r \text{ distinct}} \;
  \prod_{t=1}^{r} \lvert c_t + 1 \rangle\langle a_t + 1 \rvert_{k_t} \, ,
$$

a sum over the ordered choices of $r$ distinct slots, each moving one particle from the
label of mode $a_t$ to that of $c_t$. A one-body term thus has $p$ slot terms
and a two-body term $p (p - 1)$, however many modes there are, so this variant scales far
better than the sorted one. This is the form of a term in normal order only: read as written,
$b b^\dagger$ would map to $b^\dagger b$, without the $+ 1$. So the operator
must be in normal order, and the mapper raises an error rather than reorder it; bring it into
that form with [`normal_ordered()`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.normal_ordered). An operator that changes the boson number
has no such form and raises an error too. The mapped operator maps the symmetric subspace to
itself, so a circuit has to prepare a symmetric state for it to apply.

<a id="multiset-truncation"></a>

### Truncation

Under [`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED) there is **no** truncation defect: the reservoir holds
the bosons that are in no mode, so a number-conserving operator in normal order acts exactly on
every sector of up to $p$ bosons.

Under [`MultisetVariant.SORTED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SORTED) the product of ladder operators is truncated **step by
step**, as for [`occupation_encoding()`](qiskit_bosons.mappers.library.occupation_encoding.html.md#qiskit_bosons.mappers.library.occupation_encoding): a creation operator
applied to a state that already holds $p$ bosons leaves the truncated space and gives zero.
Every other step is exact, so a term differs from the untruncated one only where its boson
number rises above $p$ along the way:

- A term in **normal order** (all creation operators to the left of the annihilation operators)
  first lowers the boson number and then raises it, so it never rises above the larger of the
  boson numbers of the two states it connects. It maps exactly between every pair of states
  within the truncation, whether or not it conserves the boson number.
- A term in any other order can rise above both. For example $b b^\dagger$ gives zero on
  the top sector, where $b^\dagger$ leaves the truncation, instead of the $n + 1$ of
  $b^\dagger b + 1$. As with the occupation encoding, mapping does not commute with normal
  ordering here, and the two agree on every state far enough below the top for the term to stay
  within the truncation.

#### WARNING
The cutoff must bound the total boson number **reachable** under the operator being
simulated, not merely that of the initial state. An operator that conserves the boson number
never leaves the sector of its initial state, so a cutoff of its initial boson number
suffices if the operator is in normal order. A term in another order, such as
$b b^\dagger$, passes through one more boson on its way and is truncated on the top
sector, as above. Bring an operator into normal order with
[`normal_ordered()`](qiskit_bosons.operators.BosonOperator.html.md#qiskit_bosons.operators.BosonOperator.normal_ordered) before mapping it. Under
[`MultisetVariant.SYMMETRIZED`](qiskit_bosons.mappers.MultisetVariant.html.md#qiskit_bosons.mappers.MultisetVariant.SYMMETRIZED), an operator in another order raises an error.

### Usage

The number operator $n_0 = b^\dagger_0 b_0$ is diagonal, so it maps to a weighted sum of
projectors onto the states with a boson in mode 0. With two modes, each slot takes two qubits:

```pycon
>>> from qiskit_bosons.mappers import MultisetSpec
>>> from qiskit_bosons.mappers.library import multiset_encoding
>>> from qiskit_bosons.operators import BosonOperator, ann, cre
>>> spec = MultisetSpec(2, "sorted", num_modes=2)
>>> n0 = BosonOperator.from_dict({(cre(0), ann(0)): 1.0})
>>> obs = multiset_encoding(n0, spec)
>>> obs.num_qubits
4
```

Every term acts on all four qubits, and in its label `1` is the projector
$\lvert 1 \rangle\langle 1 \rvert$ and `0` is $\lvert 0 \rangle\langle 0 \rvert$,
so each term projects onto one bitstring. A label of
[`to_sparse_list()`](https://quantum.cloud.ibm.com/docs/api/qiskit/qiskit.quantum_info.SparseObservable#to_sparse_list) lists the qubits from qubit 0 up, so
reversed it is the bitstring in Qiskit’s order, which
[`MultisetSpec.bitstring_to_occupations()`](qiskit_bosons.mappers.MultisetSpec.html.md#qiskit_bosons.mappers.MultisetSpec.bitstring_to_occupations) decodes:

```pycon
>>> sorted(
...     (spec.bitstring_to_occupations(label[::-1]), round(coeff.real, 6))
...     for label, _, coeff in obs.to_sparse_list()
... )
[([1, 0], 1.0), ([1, 1], 1.0), ([2, 0], 2.0)]
```

These are the states with a boson in mode 0, each weighted by the number of its bosons in mode
0. The vacuum and $\lvert 0, 1 \rangle$ have no term, as their eigenvalue is zero.

Under the symmetrized variant the same operator is a sum over the slots, one term per slot
projecting it onto the label of mode 0, and number-changing operators are refused:

```pycon
>>> symmetrized = MultisetSpec(2, "symmetrized", num_modes=2)
>>> sorted(label for label, _, _ in multiset_encoding(n0, symmetrized).to_sparse_list())
['10', '10']
>>> multiset_encoding(BosonOperator.from_dict({(cre(0),): 1.0}), symmetrized)
Traceback (most recent call last):
    ...
ValueError: the symmetrized variant maps only operators that conserve the boson number; ...
```

Each of the two terms acts on the two qubits of one slot, `1` on its qubit 0 and `0` on its
qubit 1, which is the projector onto the label 1.
