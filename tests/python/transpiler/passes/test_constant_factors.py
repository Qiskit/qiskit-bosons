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

"""A product formula must lower a factor that acts on no mode, as the global phase it is.

Such a factor used to become an :class:`.Evolution` gate on zero modes, which the boson-to-qubit
stage could not place on any qubit.
"""

from __future__ import annotations

import pytest
from qiskit.passmanager import MultiStagePassManager
from qiskit.quantum_info import Operator
from qiskit_bosons.circuit import BosonicCircuit
from qiskit_bosons.circuit.library import Evolution
from qiskit_bosons.circuit.library.synthesis import BosonicLieTrotter, BosonicSuzukiTrotter
from qiskit_bosons.mappers import LevelSpec
from qiskit_bosons.mappers.library import occupation_encoding
from qiskit_bosons.operators import BosonOperator, ann, cre
from qiskit_bosons.transpiler import BosonicCircuitToDAG, BosonicPassManager, QuantumDAGToCircuit
from qiskit_bosons.transpiler.passes import (
    B2BSynthesis,
    B2QSynthesis,
    MapperFnEvolutionSynthesis,
    OccupationB2QLayout,
)

SPEC = LevelSpec(1, "gray")
"""One qubit per mode, so the mapper is given the same number before and after 0.2."""
TIME = 0.7
HOPPING = [([cre(0), ann(1)], 1.0), ([cre(1), ann(0)], 1.0)]
NUMBERS = [([cre(0), ann(0)], 0.3), ([cre(1), ann(1)], -0.2)]


def _lower(operator: BosonOperator, synthesis=None) -> Operator:
    """Lowers one evolution, in bosonic space with ``synthesis`` if given, else as a whole gate."""
    circuit = BosonicCircuit(2)
    circuit.append(Evolution(2, operator, time=TIME), circuit.modes)
    b2q = B2QSynthesis()
    b2q.methods["Evolution"] = MapperFnEvolutionSynthesis(
        lambda op, width: occupation_encoding(op, SPEC, width)
    )
    # the stages run in the order of their keywords
    stages = {"input": BosonicCircuitToDAG()}
    if synthesis is not None:
        stages["optimization"] = BosonicPassManager(B2BSynthesis({"Evolution": synthesis}))
    stages |= {
        "layout": OccupationB2QLayout(SPEC),
        "synthesis": b2q,
        "output": QuantumDAGToCircuit(),
    }
    return Operator(MultiStagePassManager(**stages).run(circuit))


# Each case's factors commute, so a product formula is exact and must match the whole gate,
# global phase included.
CASES = {
    "constant group": BosonOperator.from_terms_with_groups(
        [(a, c, 0) for a, c in HOPPING] + [([], 0.5, 1)]
    ),
    "constant term, ungrouped": BosonOperator.from_terms([*NUMBERS, ([], 0.5)]),
    "only a constant": BosonOperator.from_terms([([], -1.25)]),
}


@pytest.mark.parametrize("operator", CASES.values(), ids=CASES.keys())
@pytest.mark.parametrize(
    "synthesis",
    [BosonicLieTrotter(), BosonicSuzukiTrotter(order=2, reps=2)],
    ids=["lie", "suzuki2x2"],
)
def test_a_constant_factor_lowers_to_its_global_phase(operator, synthesis):
    assert _lower(operator, synthesis) == _lower(operator)


def test_an_empty_group_lowers_to_nothing():
    """A gap in the group indices is unsupported, but must not crash the lowering."""
    operator = BosonOperator.from_terms([*HOPPING, ([], 0.5)])
    operator.groups = [0, 0, 2]
    assert _lower(operator, BosonicLieTrotter()) == _lower(operator)
