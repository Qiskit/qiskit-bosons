# This code is a Qiskit project.
#
# (C) Copyright IBM 2026.
#
# This code is licensed under the Apache License, Version 2.0. You may
# obtain a copy of this license in the LICENSE.txt file in the root directory
# of this source tree or at https://www.apache.org/licenses/LICENSE-2.0.
#
# Any modifications or derivative works of this code must retain this
# copyright notice, and modified files need to carry a notice indicating
# that they have been altered from the originals.

"""Native evolution synthesis under a multiset encoding."""

from __future__ import annotations

import itertools
import math
from collections import defaultdict
from collections.abc import Sequence

from qiskit.circuit import QuantumCircuit
from qiskit.converters import circuit_to_dag
from qiskit.dagcircuit import DAGCircuit, DAGOpNode

from qiskit_bosons.mappers import MultisetSpec
from qiskit_bosons.operators import BosonOperator

from ... import B2QLayout
from . import _multiset_circuits as mc

Word = tuple[tuple[bool, int], ...]
"""A product of ladder operators, as ``(is_creation, mode)`` pairs, the rightmost acting first."""

#: Imaginary parts of a diagonal below this magnitude are taken for rounding noise.
IMAGINARY_TOLERANCE = 1e-10


def counter_width(max_total: int) -> int:
    """The number of qubits of a counter that holds every occupation up to ``max_total``."""
    return max_total.bit_length()


def native_multiset_ancillas(max_total: int) -> int:
    """The ancillas that the native multiset plugins need for terms on up to three modes.

    The recursive state preparation needs at most ``max_total - 1`` counters and a flag, and a
    diagonal term one counter per mode it acts on.
    """
    width = counter_width(max_total)
    return max((max_total - 1) * width + 1, 3 * width)


def apply_word(word: Word, occupation: dict[int, int], max_total: int) -> tuple[float, dict] | None:
    """Applies a normal-ordered word to a Fock state, given by the occupations of its modes.

    Returns the matrix element and the occupations of the resulting state, or ``None`` if the word
    annihilates the state or leads out of the truncation to at most ``max_total`` bosons. For a
    normal-ordered word, the total boson number in between never exceeds that of the result, so
    the truncation only has to be checked at the end.
    """
    occupation = dict(occupation)
    amplitude = 1.0
    for is_creation, mode in reversed(word):
        count = occupation.get(mode, 0)
        if is_creation:
            amplitude *= math.sqrt(count + 1)
            occupation[mode] = count + 1
        else:
            if count == 0:
                return None
            amplitude *= math.sqrt(count)
            occupation[mode] = count - 1
    if sum(occupation.values()) > max_total:
        return None
    return amplitude, occupation


def word_shift(word: Word) -> dict[int, int]:
    """The change of the occupation of every mode that a word causes, without the zero ones."""
    shift: dict[int, int] = defaultdict(int)
    for is_creation, mode in word:
        shift[mode] += 1 if is_creation else -1
    return {mode: delta for mode, delta in shift.items() if delta}


def _groups(operator: BosonOperator) -> list[BosonOperator]:
    groups = operator.split_out_groups()
    return [operator] if groups is None else groups


def _normal_terms(operator: BosonOperator) -> list[tuple[Word, complex]]:
    """The terms of a normal-ordered operator, each word in canonical form, equal words merged.

    The operator is not reordered: one that is not in normal order is refused. Within each word,
    the creators and the annihilators are sorted, in descending mode order, which leaves the
    operator unchanged since each kind commutes among itself.
    """
    merged: dict[Word, complex] = defaultdict(complex)
    for word, coeff in operator.iter_terms():
        actions = [is_creation for is_creation, _ in word]
        if any(not left and right for left, right in itertools.pairwise(actions)):
            raise ValueError(
                "Evolution.Multiset synthesizes only operators in normal order, with every "
                "creation operator to the left of every annihilation operator. Bring the operator "
                "into that form with normal_ordered() first."
            )
        merged[_canonical(*_parts(tuple(word)))] += complex(coeff)
    return [(word, coeff) for word, coeff in merged.items() if coeff != 0]


def _parts(word: Word) -> tuple[list[int], list[int]]:
    """The created and the annihilated modes of a normal-ordered word."""
    created = [mode for is_creation, mode in word if is_creation]
    annihilated = [mode for is_creation, mode in word if not is_creation]
    return created, annihilated


def _canonical(created: Sequence[int], annihilated: Sequence[int]) -> Word:
    """The canonical normal-ordered word: both parts in descending mode order."""
    return (
        *((True, mode) for mode in sorted(created, reverse=True)),
        *((False, mode) for mode in sorted(annihilated, reverse=True)),
    )


class MultisetEvolutionSynthesis:
    r"""A :class:`.B2QSynthesisPlugin` for transpiling :class:`.Evolution` under a multiset encoding.

    Unlike :class:`.MapperFnEvolutionSynthesis`, this plugin never maps the operator to Pauli
    terms. It builds the evolution directly from reversible circuits on the slots, which compute
    the occupations of the modes a term acts on into counter registers and load the evolution
    from them. It applies to both variants of the encoding, and supports the following groups:

    - **Diagonal groups**, whose terms leave every occupation unchanged, such as :math:`n_i`,
      :math:`n_i n_j` or the on-site interaction :math:`n_i (n_i - 1)`. The terms are grouped by
      the modes they act on, and a term whose modes all belong to a larger set joins that set, so
      that :math:`n_i` and :math:`n_i n_j` count mode :math:`i` once. For each set of modes, the
      plugin counts their occupations, applies the phase :math:`e^{-i t f(n)}` of the group's
      diagonal :math:`f` as a Walsh series over the counters, and uncounts them. This is exact.

    The operator must be in normal order, with every creation operator to the left of every
    annihilation operator; the plugin raises an error rather than reorder it. Bring it into that
    form with :meth:`~.BosonOperator.normal_ordered`. The plugin then applies its untruncated
    action within the truncation of :math:`p` bosons, which is what :func:`.multiset_encoding` maps
    it to.

    The groups of an operator (see :attr:`.BosonOperator.groups`) are synthesized one after the
    other, as one step of a product formula; an operator without groups is one group.

    .. rubric:: Ancillas

    The counters are ancillas that the layout reserves after the slots (see
    :class:`.MultisetB2QLayout`): :math:`\lceil \log_2(p + 1) \rceil` qubits per mode a term acts
    on. They end in zero.
    """

    def __init__(self, spec: MultisetSpec) -> None:
        """Initializing this plugin can be done with the arguments listed below.

        Args:
            spec: the :class:`.MultisetSpec` with which the rest of the pipeline encodes its
                registers. It must be the same spec as the layout uses.
        """
        self.spec = spec
        """The :class:`.MultisetSpec` placing the bosons of a register onto slots."""

    def run(self, in_node: DAGOpNode, out_dag: DAGCircuit, *, b2q_layout: B2QLayout) -> None:
        """Runs this transpilation plugin.

        Args:
            in_node: the input boson-based circuit instruction. When this plugin gets called, the
                ``in_node.op`` attribute `must` be of type :class:`.Evolution`.
            out_dag: the output qubit-based circuit.
            b2q_layout: the global transpilation :class:`~qiskit_bosons.transpiler.B2QLayout`
                setting.

        .. seealso::
           The documentation of :class:`.B2QSynthesisPlugin` for more detailed explanations of the
           arguments.

        Raises:
            NotImplementedError: when ``in_node`` acts on bosonic modes that are spread across
                multiple :type:`~qiskit_bosons.circuit.BosonicRegister` instances, or when a group
                has a shape this plugin does not support.
            ValueError: if a group is not Hermitian, if the register has fewer qubits than the
                slots need, or if it has fewer ancillas than a group needs.
        """
        spec, breg_indices, qreg = mc.resolve_register(self.spec, in_node, b2q_layout)
        operator = in_node.op.operator.relabel_modes(breg_indices)
        time = float(in_node.op.params[0])

        slots = mc.slot_registers(spec.max_total, spec.slot_width)
        ancillas = list(range(spec.total_width, len(qreg)))
        circuit = QuantumCircuit(len(qreg))
        for group in _groups(operator):
            terms = _normal_terms(group)
            if all(not word_shift(word) for word, _ in terms):
                _diagonal(circuit, slots, ancillas, terms, time, spec.max_total)
            else:
                raise NotImplementedError(
                    "Evolution.Multiset supports diagonal groups only. Map the evolution with "
                    "Evolution.MapperFn instead."
                )
        out_dag.compose(circuit_to_dag(circuit), qubits=list(qreg))


def _diagonal(
    circuit: QuantumCircuit,
    slots: list[list[int]],
    ancillas: Sequence[int],
    terms: list[tuple[Word, complex]],
    time: float,
    max_total: int,
) -> None:
    """Applies the evolution of a diagonal group, one set of modes at a time."""
    by_support: dict[tuple[int, ...], list[tuple[Word, complex]]] = defaultdict(list)
    for word, coeff in terms:
        by_support[tuple(sorted({mode for _, mode in word}))].append((word, coeff))

    constant = sum((coeff for _, coeff in by_support.pop((), [])), 0j)
    _check_real(constant)
    circuit.global_phase -= time * constant.real

    # a support within a larger one joins it, so that no mode is counted twice; the largest
    # supports come first, and a support joins the first of them that holds it
    joined: dict[tuple[int, ...], list[tuple[Word, complex]]] = {}
    for support in sorted(by_support, key=lambda support: (-len(support), support)):
        host = next((other for other in joined if set(support) <= set(other)), support)
        joined.setdefault(host, []).extend(by_support[support])

    width = counter_width(max_total)
    for support, items in sorted(joined.items()):
        counters = _counters(
            ancillas, len(support), width, f"a diagonal term on {len(support)} modes"
        )

        def phase(values: tuple[int, ...], support=support, items=items) -> float:
            if sum(values) > max_total:
                return 0.0
            occupation = dict(zip(support, values, strict=True))
            value = 0j
            for word, coeff in items:
                action = apply_word(word, occupation, max_total)
                if action is not None:
                    value += coeff * action[0]
            _check_real(value)
            return time * value.real

        _count_modes(circuit, slots, support, counters)
        qubits = [qubit for counter in counters for qubit in counter]
        mc.apply_phase(circuit, qubits, mc.tabulate(counters, phase))
        _uncount_modes(circuit, slots, support, counters)


def _counters(
    ancillas: Sequence[int], num_counters: int, width: int, what: str, extra: int = 0
) -> list[list[int]]:
    """Takes ``num_counters`` counters of ``width`` qubits from the front of the ancillas.

    ``extra`` more ancillas must be left after them, for the caller's flags.
    """
    mc.need_ancillas(ancillas, num_counters * width + extra, what)
    return [list(ancillas[k * width : (k + 1) * width]) for k in range(num_counters)]


def _count_modes(
    circuit: QuantumCircuit,
    slots: Sequence[mc.Register],
    modes: Sequence[int],
    counters: Sequence[mc.Register],
) -> None:
    """Counts the occupation of each mode into its counter."""
    for mode, counter in zip(modes, counters, strict=True):
        mc.count_label(circuit, slots, mode + 1, counter)


def _uncount_modes(
    circuit: QuantumCircuit,
    slots: Sequence[mc.Register],
    modes: Sequence[int],
    counters: Sequence[mc.Register],
) -> None:
    """Undoes :func:`_count_modes`."""
    for mode, counter in reversed(list(zip(modes, counters, strict=True))):
        mc.uncount_label(circuit, slots, mode + 1, counter)


def _check_real(value: complex) -> None:
    if abs(value.imag) > IMAGINARY_TOLERANCE * max(1.0, abs(value.real)):
        raise ValueError(
            "the group is not Hermitian: its diagonal has an imaginary part, and its evolution "
            "would not be unitary"
        )
