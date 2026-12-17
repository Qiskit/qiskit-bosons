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
from collections.abc import Iterator, Sequence
from typing import cast

from qiskit.circuit import QuantumCircuit
from qiskit.converters import circuit_to_dag
from qiskit.dagcircuit import DAGCircuit, DAGOpNode

from qiskit_bosons.mappers import MultisetSpec, MultisetVariant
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

    The recursive state preparation needs at most ``max_total - 1`` counters and a flag, a
    diagonal term one counter per mode it acts on, and a word with its adjoint under the sorted
    variant one counter per mode, a room bit, a flag and a branch qubit.
    """
    width = counter_width(max_total)
    return max((max_total - 1) * width + 1, 3 * width + 3)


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


def occupation_tuples(num_counters: int, max_total: int) -> Iterator[tuple[int, ...]]:
    """Every tuple of occupations of ``num_counters`` modes with at most ``max_total`` bosons."""
    if num_counters == 0:
        yield ()
        return
    for first in range(max_total + 1):
        for rest in occupation_tuples(num_counters - 1, max_total - first):
            yield (first, *rest)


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
    - **A word and its adjoint**, :math:`c X + c^* X^\dagger` for a normal-ordered word :math:`X`
      that changes some occupation, such as a hopping term or :math:`b^\dagger_j b^\dagger_l b_i`.

      - Under :attr:`.MultisetVariant.SORTED`, a Fock state is one bitstring, and :math:`X` maps
        it to at most one other, :math:`X \lvert m \rangle = \alpha(m) \lvert \tau(m) \rangle`.
        Of the two words, the plugin takes for :math:`X` the one that does not lower the total
        boson number. It flags the states :math:`\tau(m)` in a branch qubit, moves them back to
        :math:`m` by removing and inserting labels in the sorted slots, rotates the branch qubit
        by :math:`t \lvert c \rvert \alpha(m)` (loaded from the counters), and undoes the first
        two steps.

        That is exact if the links :math:`m \to \tau(m)` are disjoint pairs. A word that can act
        twice within the truncation (a hopping term with :math:`p \geq 2`, for example) forms
        chains of three or more states instead. The plugin then splits the links into two
        classes by the parity :math:`\lfloor n_i / \lvert \delta_i \rvert \rfloor \bmod 2`, where
        :math:`n_i` is the lower of the two occupations on the link of a mode :math:`i` whose
        occupation the word changes by :math:`\delta_i`. It alternates along every chain, so each
        class consists of disjoint pairs, and it is the same for :math:`X` and for
        :math:`X^\dagger`, so the result does not depend on which of them the group holds first.
        The class with even parity is applied first. The evolution becomes
        the product of the two classes' evolutions, one step of a first-order product formula:
        its error is of order :math:`t^2`, so over :math:`r` repetitions of an evolution of
        total time :math:`T` it is of order :math:`T^2 / r` and vanishes as :math:`r` grows.
      - Under :attr:`.MultisetVariant.SYMMETRIZED`, a one-body word :math:`b^\dagger_c b_a` acts on
        every slot on its own, and the slot terms commute, so the evolution is exactly one
        two-level rotation between the labels of :math:`a` and :math:`c` per slot. Words that
        move two or more bosons are not supported.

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
    on. A word and its adjoint under the sorted variant need two more (a flag for the insertions
    and the branch qubit), and one more if the word changes the total boson number by
    :math:`\delta` and does not act on every mode of the register: a bit that records whether the
    slot :math:`p - \lvert \delta \rvert` is empty, so whether a state has room for
    :math:`\lvert \delta \rvert` more bosons. A word on every mode reads that from the counters. A
    two-level rotation under the symmetrized variant needs one flag. All of them end in zero.

    The angles of a rotation are loaded either as a Walsh series over the counters or by a lookup
    over the occupations within the truncation, whichever is estimated to need fewer ``CX``
    gates.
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
        num_modes = cast(int, spec.num_modes)
        operator = in_node.op.operator.relabel_modes(breg_indices)
        time = float(in_node.op.params[0])

        slots = mc.slot_registers(spec.max_total, spec.slot_width)
        ancillas = list(range(spec.total_width, len(qreg)))
        circuit = QuantumCircuit(len(qreg))
        for group in _groups(operator):
            terms = _normal_terms(group)
            if all(not word_shift(word) for word, _ in terms):
                _diagonal(circuit, slots, ancillas, terms, time, spec.max_total)
                continue
            pair = _word_pair(terms)
            if len(terms) == 1:
                raise ValueError(
                    "the group is not Hermitian: it holds a word without its adjoint, and its "
                    "evolution would not be unitary"
                )
            if pair is not None and spec.variant == MultisetVariant.SORTED:
                _sorted_word_evolution(
                    circuit, slots, ancillas, *pair, time, spec.max_total, num_modes
                )
                continue
            if pair is not None and _is_one_body(pair[0]):
                _symmetrized_hopping(circuit, slots, ancillas, *pair, time)
                continue
            supported = (
                "diagonal groups and a normal-ordered word with its adjoint"
                if spec.variant == MultisetVariant.SORTED
                else "diagonal groups and a one-body word b^+_c b_a with its adjoint"
            )
            raise NotImplementedError(
                f"Evolution.Multiset supports {supported} under the {spec.variant} variant, not "
                f"this group of {len(terms)} terms. Split the operator into such groups, or map "
                "the evolution with Evolution.MapperFn instead."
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


def _adjoint(word: Word) -> Word:
    created, annihilated = _parts(word)
    return _canonical(annihilated, created)


def _net(word: Word) -> int:
    """The change of the total boson number that a word causes."""
    created, annihilated = _parts(word)
    return len(created) - len(annihilated)


def _word_pair(terms: list[tuple[Word, complex]]) -> tuple[Word, complex] | None:
    r"""The word :math:`X` and coefficient :math:`c` of a group :math:`c X + c^* X^\dagger`.

    Of the two words, :math:`X` is the one that does not lower the total boson number, whichever
    the group holds first; the group is the same either way.
    """
    if len(terms) != 2:
        return None
    (word, coeff), (other, other_coeff) = terms
    if _adjoint(word) != other:
        return None
    if abs(other_coeff - coeff.conjugate()) > IMAGINARY_TOLERANCE * max(1.0, abs(coeff)):
        raise ValueError(
            "the group is not Hermitian: the coefficient of the adjoint word is not the complex "
            "conjugate of the word's, and its evolution would not be unitary"
        )
    return (other, other_coeff) if _net(word) < 0 else (word, coeff)


def _is_one_body(word: Word) -> bool:
    created, annihilated = _parts(word)
    return len(created) == len(annihilated) == 1


def _symmetrized_hopping(
    circuit: QuantumCircuit,
    slots: list[list[int]],
    ancillas: Sequence[int],
    word: Word,
    coeff: complex,
    time: float,
) -> None:
    """Rotates every slot between the labels of a one-body word, exactly."""
    (created,), (annihilated,) = _parts(word)
    mc.need_ancillas(ancillas, 1, "a one-body word")
    phase = math.atan2(coeff.imag, coeff.real)
    magnitude = time * abs(coeff)
    for slot in slots:
        with mc.two_level_frame(circuit, slot, annihilated + 1, created + 1) as frame:
            # never empty: a word on two modes needs N >= 2, so a slot has at least two bits
            every_value = [(value,) for value in range(1 << len(frame.rest))]

            def angle(values: tuple[int, ...], rest_value=frame.rest_value) -> float:
                return magnitude if values == (rest_value,) else 0.0

            # with the source on |0> of the pivot, H = Re(c) X + Im(c) Y; on |1>, the Y part
            # flips sign
            circuit.rz(-frame.sign * phase, frame.pivot)
            mc.load_rotation(
                circuit, [frame.rest], angle, every_value, frame.pivot, "x", ancillas[0]
            )
            circuit.rz(frame.sign * phase, frame.pivot)


def parity_class(occupation: int, step: int) -> int:
    r"""The parity :math:`\lfloor n / \lvert \delta \rvert \rfloor \bmod 2` of an occupation.

    A word that changes the occupation of a mode by :math:`\delta \neq 0` moves along a chain of
    states on which this parity alternates, so it splits the links of the chain into two classes of
    disjoint pairs.
    """
    if step == 0:
        raise ValueError("the step of the occupation must not be zero")
    return (occupation // abs(step)) % 2


class _Word:
    """The classical action of a normal-ordered word on the occupations of the modes it touches.

    The word must not lower the total boson number (:func:`_word_pair` picks that one of a word
    and its adjoint). If it raises it by ``net``, it acts only on states with room for ``net`` more
    bosons, which in sorted slots is whether slot ``max_total - net`` is empty: the *room bit*, the
    last of the values this class reads. A word that touches every mode of the register needs no
    room bit, since the counters then hold the total boson number.
    """

    def __init__(self, word: Word, max_total: int, num_modes: int | None = None) -> None:
        self.word = word
        self.adjoint = _adjoint(word)
        self.max_total = max_total
        self.created, self.annihilated = _parts(word)
        self.shift = word_shift(word)
        self.modes = sorted({mode for _, mode in word})
        self.net = _net(word)
        if self.net < 0:
            raise ValueError("the word must not lower the total boson number")
        # the most bosons a state can hold for the word to act on it, and the slot that tells
        self.limit = max_total - self.net
        closed = num_modes is not None and len(self.modes) == num_modes
        self.has_room_bit = self.net > 0 and not closed
        # the parity mode: a mode whose occupation the word changes, by the smallest step
        self.parity_mode = min(self.shift, key=lambda mode: (abs(self.shift[mode]), mode))

    def occupation(self, values: tuple[int, ...]) -> dict[int, int]:
        return dict(zip(self.modes, values[: len(self.modes)], strict=True))

    def has_room(self, values: tuple[int, ...]) -> bool:
        if self.has_room_bit:
            return bool(values[-1])
        return sum(values) <= self.limit

    def domain(self) -> Iterator[tuple[int, ...]]:
        """The values of the counters (and the room bit) of the Fock states in the truncation."""
        for values in occupation_tuples(len(self.modes), self.max_total):
            if not self.has_room_bit:
                yield values
                continue
            if sum(values) <= self.limit:
                yield (*values, 1)
            yield (*values, 0)  # the other modes fill the room slot

    def _apply(self, word: Word, occupation: dict) -> tuple[float, dict] | None:
        # the counters see only the word's modes, so the truncation is the room's to enforce
        return apply_word(word, occupation, 2 * self.max_total + len(self.word))

    def forward(self, values: tuple[int, ...]) -> tuple[float, dict] | None:
        """``X`` on a state, or ``None`` if it annihilates it or leaves the truncation."""
        if not self.has_room(values):
            return None
        return self._apply(self.word, self.occupation(values))

    def backward(self, values: tuple[int, ...]) -> tuple[float, dict] | None:
        """The adjoint word on a state, or ``None`` if the state is not ``X`` of another one.

        The adjoint does not raise the total boson number, so its image stays in the truncation.
        """
        return self._apply(self.adjoint, self.occupation(values))

    def parity(self, source: dict) -> int:
        """The class of the link from ``source``, the same for the word and for its adjoint.

        It is the parity of the lower occupation of the parity mode on the link's two states.
        """
        step = self.shift[self.parity_mode]
        return parity_class(source[self.parity_mode] + min(step, 0), step)

    def _images(self) -> Iterator[dict]:
        """The targets of the links within the truncation.

        A state has a link if the word maps it into the truncation when the other modes are empty,
        which is the case that leaves it the most room.
        """
        for values in occupation_tuples(len(self.modes), self.max_total):
            image = apply_word(self.word, self.occupation(values), self.max_total)
            if image is not None:
                yield image[1]

    def has_links(self) -> bool:
        return next(self._images(), None) is not None

    def acts_twice(self) -> bool:
        """Whether some state within the truncation is the middle of a chain of links."""
        return any(
            apply_word(self.word, image, self.max_total) is not None for image in self._images()
        )


def word_needs_split(word: Word, max_total: int) -> bool:
    """Whether a word's links form chains within the truncation, so that they need two classes.

    The register is assumed to hold other modes, which can fill the slots.
    """
    return _Word(word if _net(word) >= 0 else _adjoint(word), max_total).acts_twice()


def _sorted_word_evolution(
    circuit: QuantumCircuit,
    slots: list[list[int]],
    ancillas: Sequence[int],
    word: Word,
    coeff: complex,
    time: float,
    max_total: int,
    num_modes: int,
) -> None:
    """The evolution of ``c X + c^* X^dagger`` on sorted slots, by compute, rotate, uncompute."""
    action = _Word(word, max_total, num_modes)
    if not action.has_links():
        return  # the word annihilates every state within the truncation
    width = counter_width(max_total)
    num_counters = len(action.modes)
    room_bits = 1 if action.has_room_bit else 0
    counters = _counters(ancillas, num_counters, width, "this word", extra=room_bits + 2)
    registers = counters + ([[ancillas[num_counters * width]]] if room_bits else [])
    flag = ancillas[num_counters * width + room_bits]
    branch = ancillas[num_counters * width + room_bits + 1]
    domain = list(action.domain())
    domain_set = set(domain)
    counts = list(occupation_tuples(num_counters, max_total))
    classes = ({0}, {1}) if action.acts_twice() else ({0, 1},)
    phase = math.atan2(coeff.imag, coeff.real)
    magnitude = abs(coeff)
    counter_of = dict(zip(action.modes, counters, strict=True))

    def room(qc: QuantumCircuit) -> None:
        """Computes or uncomputes the room bit of the current slots."""
        if room_bits:
            mc.flip_if_equal(qc, slots[action.limit], 0, registers[-1][0])

    # the counters hold the occupations of the current slots throughout, so they are counted once
    _count_modes(circuit, slots, action.modes, counters)
    for parities in classes:

        def is_target(values: tuple[int, ...], parities=parities) -> bool:
            source = action.backward(values)
            return source is not None and action.parity(source[1]) in parities

        def angle(values: tuple[int, ...], parities=parities) -> float:
            if values not in domain_set:
                return 0.0
            target = action.forward(values)
            if target is None or action.parity(action.occupation(values)) not in parities:
                return 0.0
            return time * magnitude * target[0]

        # V: flag the targets in the branch qubit, and move them back to their sources, updating
        # the counters along with the labels, so that they hold the counts of the source
        move = QuantumCircuit(circuit.num_qubits)
        mc.flip_if(move, counters, is_target, branch, domain=counts)
        controls = [(branch, 1)]
        for mode in action.created:
            mc.remove_label(move, slots, mode + 1, flag, controls)
            mc.subtract_one(move, counter_of[mode], controls)
        for mode in action.annihilated:
            mc.insert_label(move, slots, mode + 1, flag, controls)
            mc.add_one(move, counter_of[mode], controls)

        circuit.compose(move, inplace=True)
        # on |m, 0> and |m, 1> = |tau(m)>, H = alpha(m) (Re(c) X + Im(c) Y) on the branch qubit
        room(circuit)
        circuit.rz(-phase, branch)
        mc.load_rotation(circuit, registers, angle, domain, branch, "x", flag)
        circuit.rz(phase, branch)
        room(circuit)
        circuit.compose(move.inverse(), inplace=True)
    _uncount_modes(circuit, slots, action.modes, counters)
