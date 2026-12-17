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

"""The preset transpiler pipeline based on a multiset boson-to-qubit encoding."""

from __future__ import annotations

import functools
from typing import Any

from qiskit.passmanager import MultiStagePassManager
from qiskit.transpiler import generate_preset_pass_manager

from qiskit_bosons.mappers import MultisetSpec
from qiskit_bosons.mappers.library import multiset_encoding

from .. import BosonicCircuitToDAG, BosonicPassManager, QuantumDAGToCircuit
from ..passes import (
    B2BSynthesis,
    B2QSynthesis,
    B2QSynthesisConfig,
    MultisetB2QLayout,
)
from ..passes.synthesis.evolution_multiset import native_multiset_ancillas


def generate_preset_multiset_pass_manager(
    spec: MultisetSpec,
    *,
    evolution_method: str = "MapperFn",
    num_ancillas: int | None = None,
    **kwargs,
) -> MultiStagePassManager:
    """Generates a preset transpiler pipeline for a multiset encoding, from a :class:`.MultisetSpec`.

    The pipeline has the stages of :func:`.generate_preset_occupation_pass_manager`, with the
    layout, the state preparation and the operator mapping all derived from the one ``spec``:
    :class:`.MultisetB2QLayout`, :class:`.MultisetInitializeModesSynthesis` and
    :func:`.multiset_encoding`.

    The two variants serve different purposes:

    - Under :attr:`.MultisetVariant.SYMMETRIZED`, every term of an operator maps to a number of
      terms that does not grow with the number of modes. The mapper refuses operators that change
      the boson number, and preparing a superposition of Fock states is limited to small registers
      (see :class:`.MultisetInitializeModesSynthesis`).
    - Under either variant the encoding trades gates for qubits. A mapped term acts on whole slots,
      so its evolution is a multi-controlled rotation, which costs more ``CX`` gates than a term of
      an occupation encoding, an overhead that grows with the number of modes, as does the saving
      in qubits. Choose this pipeline when the number of qubits is the binding constraint. The
      guide :ref:`multiset_encoding_explanation` compares the costs.
    - Under :attr:`.MultisetVariant.SORTED`, the mapped operators grow with the number of states of
      the truncation (see :func:`.multiset_encoding`), so the pipeline is an exact reference for
      small registers rather than a scalable route to a circuit.

    The ``evolution_method`` names the plugin that synthesizes every :class:`.Evolution`:

    - ``"MapperFn"`` (the default) maps the operator to Pauli terms with
      :func:`.multiset_encoding` (see :class:`.MapperFnEvolutionSynthesis`).
    - ``"Multiset"`` maps no operator to Pauli terms. :class:`.MultisetEvolutionSynthesis` builds
      the evolution from reversible circuits on the slots, and the pipeline reserves the ancillas
      that this plugin and the recursive state preparation of
      :class:`.MultisetInitializeModesSynthesis` need. A group that this plugin does not support
      raises an error that names ``Evolution.MapperFn`` as the remedy.
    - Any other name selects the plugin registered as ``Evolution.<name>``, constructed with the
      ``spec``.

    .. note::
       A spec that leaves the number of modes open serves circuits of any width, and the slot width
       follows from each register's number of modes. A spec that fixes it only supports registers
       with exactly that many modes.

    Args:
        spec: the :class:`.MultisetSpec` with the cutoff of the total boson number and the variant.
        evolution_method: the name of the ``Evolution`` synthesis plugin, ``"MapperFn"`` or
            ``"Multiset"`` among the built-in ones.
        num_ancillas: the number of helper qubits that the layout reserves after the slots of every
            register (see :class:`.MultisetB2QLayout`). By default, with ``"Multiset"``, enough for
            the state preparation and for every term that acts on up to three modes, and none
            otherwise.
        kwargs: any additional keyword arguments are forwarded to
            :external:func:`~qiskit.transpiler.generate_preset_pass_manager` whose output is used
            for the ``qubit`` stage. Without any, that stage uses Qiskit's defaults.

    Returns:
        The preset staged boson-to-qubit transpiler pipeline.
    """
    optimization = BosonicPassManager(B2BSynthesis({"ModeRotation": "Clements"}))

    if num_ancillas is None:
        num_ancillas = (
            native_multiset_ancillas(spec.max_total) if evolution_method == "Multiset" else 0
        )
    layout = BosonicPassManager(MultisetB2QLayout(spec, num_ancillas=num_ancillas))

    evolution: tuple[str, tuple[Any, ...]]
    if evolution_method == "MapperFn":
        evolution = ("MapperFn", (functools.partial(_map, spec=spec),))
    else:
        evolution = (evolution_method, (spec,))
    config: B2QSynthesisConfig = {
        "Evolution": evolution,
        "InitializeModes": ("Multiset", (spec,)),
    }

    return MultiStagePassManager(
        input=BosonicCircuitToDAG(),
        optimization=optimization,
        layout=layout,
        synthesis=B2QSynthesis(config),
        qubit=generate_preset_pass_manager(**kwargs),
        output=QuantumDAGToCircuit(),
    )


def _map(operator, num_modes, *, spec):
    """Adapts :func:`.multiset_encoding` to the ``(operator, num_modes)`` mapper-fn signature.

    Private and bound to the ``spec`` of the preset, for the reasons given at the occupation
    preset's counterpart. The operator is mapped onto the slots that ``spec`` gives a register of
    ``num_modes`` modes, whatever modes the operator itself reaches.
    """
    return multiset_encoding(operator, spec.resolve(num_modes))
