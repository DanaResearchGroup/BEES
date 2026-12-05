#!/usr/bin/env python3
"""Enumerate-once control: generate every reachable reaction, then integrate once.

Same input file as the iterative run, but no edge selection: every participant is placed
in the core. Writes to <project_directory>/enumerate_once/output/.

usage (from the repository root): python projects/fattyAcidSynthesis/enumerate_once.py -i <input.yml>
"""
import argparse
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))


def _load_env():
    """Load .env.bees before any bees import, as BEES.py does."""
    env_file = REPO / ".env.bees"
    if not env_file.is_file():
        return
    for line in env_file.read_text().splitlines():
        match = re.match(r"^(?:export\s+)?([A-Za-z_][A-Za-z0-9_]*)=(.*)$", line.strip())
        if match:
            os.environ[match.group(1)] = match.group(2).strip().strip("'\"")


_load_env()

import numpy as np

import bees.common as common
from bees.cofactors import FIXED_CO2_CONCENTRATION_MM, GENERAL_COFACTORS, is_co2_label
from bees.core_edge_model import SpeciesData
from bees.enlarger import IterativeEnlarger
from bees.exporter import EnlargerExporter
from bees.main import BEES, resolve_db_path
from bees.reaction_generator import ReactionGenerator
from bees.rules import load_rules
from bees.simulator import ODESimulator
from free_acids import summary_lines

MAX_ROUNDS = 100


def _ensure_core(model, label):
    if model.is_core_species(label):
        return
    if is_co2_label(label):
        model.add_core_species(SpeciesData(
            label=label, concentration=FIXED_CO2_CONCENTRATION_MM,
            initial_concentration=FIXED_CO2_CONCENTRATION_MM, constant=True,
        ))
        return
    model.add_core_species(SpeciesData(label=label, concentration=0.0, initial_concentration=0.0))


def expand(seeds, react, max_rounds=MAX_ROUNDS):
    """Call ``react(batch) -> product labels`` on new species until none appear.

    Returns the number of rounds. Stops the run if species are still unexpanded after
    ``max_rounds``, because the network would then be incomplete.
    """
    seen = set()

    def unexpanded(labels):
        new = {}
        for label in labels:
            key = label.lower().strip()
            if key not in seen and key not in GENERAL_COFACTORS:
                new.setdefault(key, label)
        return new

    frontier = unexpanded(seeds)
    rounds = 0
    while frontier:
        if rounds == max_rounds:
            raise SystemExit(f"enumeration incomplete after {max_rounds} rounds; not yet "
                             f"expanded: {', '.join(sorted(frontier.values()))}")
        rounds += 1
        seen.update(frontier)
        frontier = unexpanded(react(list(frontier.values())))
    return rounds


def enumerate_network(app):
    db_path = resolve_db_path(
        app.bees_object.database.name,
        app.logger,
        getattr(app.bees_object.database, "missing_policy", "error"),
    )
    generator = ReactionGenerator(
        bees_object=app.bees_object, logger=app.logger, output_directory=app.output_directory,
    )
    generator.load_kinetic_database(db_path, ontology=app.ontology)
    enlarger = IterativeEnlarger(
        bees_object=app.bees_object, reaction_generator=generator,
        logger=app.logger, output_directory=app.output_directory,
    )
    load_rules().reset_baselines()
    enlarger._initialise_model()
    generator.ensure_estimator_initialized()

    def react(batch):
        found = []
        for rxn in enlarger._generate_reactions_for_species(batch):
            for label in list(rxn.reactant_labels) + list(rxn.product_labels):
                _ensure_core(enlarger.model, label)
                found.append(label)
            enlarger.model.add_reaction(rxn)
        return found

    expand([sp.label for sp in app.bees_object.species
            if sp.reactive and not getattr(sp, "solvent", False)], react)

    for sp in list(enlarger.model.edge_species):
        enlarger.model.promote_species_to_core(sp.label)
    enlarger.model.reclassify_reactions()
    enlarger._attach_thermo_to_reactions()
    enlarger.model.reset_concentrations_to_initial()
    return enlarger


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("-i", "--input", required=True, help="BEES input YAML")
    args = parser.parse_args()

    data = common.read_yaml_file(args.input)
    data["project"] = f"{data['project']}_enumerate_once"
    data["project_directory"] = f"{data['project_directory']}/enumerate_once"
    app = BEES(input_data=data)
    enlarger = enumerate_network(app)
    model = enlarger.model
    if model.edge_reactions or model.edge_species:
        raise SystemExit("enumerated model still has an edge")

    simulator = ODESimulator(model, logger=enlarger.logger)
    result = simulator.simulate(
        end_time=enlarger.end_time, method=enlarger.ode_method,
        rtol=enlarger.ode_rtol, atol=enlarger.ode_atol, interrupt_simulation_tol=None,
    )
    if not result.success:
        raise SystemExit(f"ODE integration failed: {result.message}")

    out = Path(app.output_directory)
    labels = [str(label) for label in result.species_labels]
    np.savez_compressed(out / "trajectory.npz", t=result.t, y=result.y, labels=np.array(labels))
    simulator.export_ode_equations(
        output_path=str(out / "ode_equations.txt"), iteration=0, end_time=enlarger.end_time,
    )
    model.reset_concentrations_to_initial()  # SBML initial values, not the end state
    EnlargerExporter(
        model=model, profiles=[result], output_directory=str(out), logger=app.logger,
        reaction_id_by_sig={}, reaction_first_seen_iter={}, reaction_core_enter_iter={},
        reaction_obj_by_sig={}, iteration_summaries=[], bees_object=app.bees_object,
    ).export_sbml()

    conc = {label.lower().strip(): result.y[i] for i, label in enumerate(labels)}
    print(f"core reactions: {len(model.core_reactions)}")
    print(f"edge reactions: {len(model.edge_reactions)}")
    print("\n".join(summary_lines(result.t, conc)))


if __name__ == "__main__":
    main()
