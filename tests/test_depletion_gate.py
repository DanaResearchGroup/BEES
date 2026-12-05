#!/usr/bin/env python3

"""A consumed, non-constant reactant without a Km must not be consumed once it runs out."""

import logging
import re
from unittest.mock import MagicMock

import numpy as np
import pytest

from bees.conservator import Conservator
from bees.core_edge_model import CoreEdgeModel, SpeciesData
from bees.flux_calculator import (
    DEPLETION_GATE_KM,
    _compute_mm_rate_legacy,
    compute_mm_rate_and_den,
    compute_reversible_mm_rate,
    format_rate_law,
    missing_km_reactants,
    rate_law_spec,
)
from bees.simulator import ODESimulator, _VectorizedRHS
from bees.thermodynamics import ThermoData

ENZ = {"acps": 0.001}


def _rxn(km_per_substrate, products=("holo-[ACP]", "PAP"), reversible=False, thermo=None,
         reactants=("apo-[ACP]", "CoA")):
    rxn = MagicMock()
    rxn.enzyme_label = "AcpS"
    rxn.ec_number = "EC 2.7.8.7"
    rxn.substrate_label = reactants[0]
    rxn.reactant_labels = list(reactants)
    rxn.product_labels = list(products)
    stoich = {r: -1 for r in reactants}
    stoich.update({p: 1 for p in products})
    rxn.stoichiometry = stoich
    rxn.kinetics.kcat = 0.5
    rxn.kinetics.vmax = None
    rxn.kinetics.km = None
    rxn.kinetics.km_per_substrate = dict(km_per_substrate)
    rxn.rate_law = "MM"
    rxn.feedback_inhibitors = None
    rxn.template = MagicMock(reversible=reversible)
    rxn.thermo = thermo
    return rxn


def _product_inhibited():
    return _rxn({"CoA": 0.01, "holo-[ACP]": 0.008, "PAP": 0.003})


def _legacy():
    return _rxn({"CoA": 0.01})


def _gate(s):
    return s / (s + DEPLETION_GATE_KM)


def test_missing_km_reactants_skips_constant_and_solvent():
    rxn = _rxn({"CoA": 0.01}, reactants=("apo-[ACP]", "CoA", "H2O", "buffer"))
    assert missing_km_reactants(rxn, constant_species={"buffer"}) == ["apo-[ACP]"]


@pytest.mark.parametrize("factory", [_product_inhibited, _legacy])
def test_rate_is_zero_when_reactant_without_km_is_absent(factory):
    v, _ = compute_mm_rate_and_den(factory(), {"apo-[acp]": 0.0, "coa": 1.0}, ENZ)
    assert v == 0.0


@pytest.mark.parametrize("factory", [_product_inhibited, _legacy])
def test_gate_multiplies_rate_and_leaves_denominator(factory):
    rxn = factory()
    s = 3.0 * DEPLETION_GATE_KM
    v_lo, d_lo = compute_mm_rate_and_den(rxn, {"apo-[acp]": s, "coa": 1.0}, ENZ)
    v_hi, d_hi = compute_mm_rate_and_den(rxn, {"apo-[acp]": 1e3, "coa": 1.0}, ENZ)
    assert d_lo == pytest.approx(d_hi)
    assert v_lo == pytest.approx(v_hi * _gate(s) / _gate(1e3))


def test_legacy_helper_is_gated():
    assert _compute_mm_rate_legacy(_legacy(), {"apo-[acp]": 0.0, "coa": 1.0}, 1.0) == 0.0


def test_constant_reactant_without_km_is_not_gated():
    conc = {"apo-[acp]": 0.0, "coa": 1.0}
    v, _ = compute_mm_rate_and_den(_legacy(), conc, ENZ, constant_species={"apo-[acp]"})
    assert v == pytest.approx(0.5 * 0.001 * (1.0 / 1.01))


def test_reversible_path_gates_exempt_reactant_that_can_run_out():
    thermo = ThermoData(dgr_prime_kJmol=-1.0, sigma_kJmol=1.0, keq=100.0, kcat_rev=1.0,
                        irreversible=False, source="equilibrator")
    rxn = _rxn({"A": 0.1, "B": 0.1}, reactants=("A", "diphosphate"), products=("B",),
               reversible=True, thermo=thermo)
    s = DEPLETION_GATE_KM
    conc = {"a": 1.0, "diphosphate": s, "b": 0.0}
    full = compute_reversible_mm_rate(rxn, conc, ENZ, constant_species={"diphosphate"})
    assert compute_reversible_mm_rate(rxn, conc, ENZ) == pytest.approx(full * _gate(s))


def _formula_value(rxn, conc):
    spec = rate_law_spec(rxn, ENZ)
    names = {}

    def c(lab):
        key = "c_" + re.sub(r"\W", "_", lab)
        names[key] = conc.get(lab.lower(), 0.0)
        return key

    def km(lab, role):
        key = f"km_{role}_" + re.sub(r"\W", "_", lab)
        terms = spec.substrates if role == "S" else spec.products
        names[key] = next(k for name, k, _ in terms if name == lab)
        return key

    expr = format_rate_law(spec, c, km, vf=f"{spec.kcat!r} * {ENZ['acps']!r}")
    return eval(expr.replace("^", "**"), {"__builtins__": {}}, names)


@pytest.mark.parametrize("factory", [_product_inhibited, _legacy])
@pytest.mark.parametrize("apo", [0.0, 2e-6, 0.01])
def test_written_formula_matches_simulator(factory, apo):
    rxn = factory()
    conc = {"apo-[acp]": apo, "coa": 0.5, "holo-[acp]": 0.01, "pap": 0.0}
    v, _ = compute_mm_rate_and_den(rxn, conc, ENZ)
    assert _formula_value(rxn, conc) == pytest.approx(v, rel=1e-9, abs=1e-18)


def _rhs(rxn, species):
    return _VectorizedRHS(
        species_labels=species,
        reactions=[rxn],
        alias_to_model_label={s.lower(): s.lower() for s in species},
        enzyme_conc_map=ENZ,
        constant_mask=np.zeros(len(species), dtype=bool),
    )


@pytest.mark.parametrize("factory", [_product_inhibited, _legacy])
def test_vectorized_rhs_is_gated_for_vectors_and_matrices(factory):
    species = ["apo-[ACP]", "CoA", "holo-[ACP]", "PAP"]
    rhs = _rhs(factory(), species)
    y = np.array([0.0, 1.0, 0.0, 0.0])
    assert rhs.compute_v(y)[0] == 0.0
    assert rhs.compute_v(np.column_stack([y, y]))[0].tolist() == [0.0, 0.0]


def _acp_model():
    rxn = _product_inhibited()
    model = CoreEdgeModel()
    for label, conc, constant in (
        ("apo-[ACP]", 0.001, False), ("CoA", 1.0, False), ("holo-[ACP]", 0.009, False),
        ("PAP", 0.0, False), ("AcpS", 0.001, True),
    ):
        model.add_core_species(SpeciesData(
            label=label, concentration=conc, initial_concentration=conc,
            constant=constant, is_enzyme=constant,
        ))
    model.add_reaction(rxn)
    return model


@pytest.mark.parametrize("interrupt", [None, 1e9])
def test_acp_pool_is_conserved_after_apo_runs_out(interrupt):
    result = ODESimulator(_acp_model()).simulate(end_time=3000.0, interrupt_simulation_tol=interrupt)
    assert result.success
    idx = {lab.lower(): i for i, lab in enumerate(result.species_labels)}
    apo = result.y[idx["apo-[acp]"]]
    total = apo + result.y[idx["holo-[acp]"]]
    assert apo[-1] < 1e-5
    np.testing.assert_allclose(total, 0.01, rtol=1e-6)


def test_simulator_warns_once_about_gated_reaction():
    logger = MagicMock()
    model = _acp_model()
    for _ in range(2):
        ODESimulator(model, logger=logger).simulate(end_time=1.0)
    gate_warnings = [c for c in logger.warning.call_args_list if "no Km" in str(c)]
    assert len(gate_warnings) == 1
    assert "apo-[ACP]" in str(gate_warnings[0])


def test_conservator_warns_once_on_significant_negative(caplog):
    cons = Conservator(["apo-[ACP]", "holo-[ACP]"])
    with caplog.at_level(logging.WARNING):
        cons.clip(np.array([-1e-9, 0.01]))
        assert not caplog.records
        cons.clip(np.array([-0.2, 0.21]))
        cons.clip(np.array([-0.3, 0.31]))
    assert len(caplog.records) == 1
    assert "apo-[acp]" in caplog.records[0].getMessage()
