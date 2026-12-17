"""Always-on physics paths keep main's conditions, and ecoli.csv loads as published.

1. ``hydrophobic_chain_length_km`` scales an acyl Km when a chain length is detected.
2. ``acp_coa_thermo_substitution`` maps a known acyl-[ACP] label, after any user mapping.
3. ``acp_conserved_pool`` redistributes the [ACP] pool when such species are present.
4. A hand-added row and a hand-edited cell in ``ecoli.csv`` both survive loading.

A run keeps a record of which rules and paths fired (name -> count), on the result
dict and in ``<output>/fired_rules.json``.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np
import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
FAS_INPUTS = sorted((REPO / "projects" / "fattyAcidSynthesis").glob("*/input.yml"))
FAS_CALIBRATIONS = (
    "fabI_enoyl_reductase_measured_kcat",
    "tesa_long_chain_preference",
)
REMOVED_SWITCHES = (
    "hydrophobic_chain_length_km",
    "acp_coa_thermo_substitution",
    "acp_conserved_pool",
    "ecoli_fas_curation",
)


# ---------------------------------------------------------------------------
# Fakes
# ---------------------------------------------------------------------------

@dataclass
class FakeKinetics:
    kcat: Optional[float] = None
    km: Optional[float] = None
    km_per_substrate: Optional[dict] = None
    compound_smiles: Optional[dict] = None


@dataclass
class FakeReaction:
    enzyme_label: str = "E1"
    ec_number: Optional[str] = None
    reactant_labels: list = field(default_factory=list)
    product_labels: list = field(default_factory=list)
    stoichiometry: dict = field(default_factory=dict)
    kinetics: Optional[FakeKinetics] = None
    thermo: Optional[object] = None


_DECANOYL_COA = (
    "CCCCCCCCCC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H]"
    "(n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)(O)O"
)


def _acyl_coa_reaction():
    """A non-FAS acyl-CoA thioesterase step: decanoyl-CoA + H2O -> decanoate + CoA."""
    return FakeReaction(
        enzyme_label="AcylCoAThioesterase",
        ec_number="EC 3.1.2.20",
        reactant_labels=["decanoyl-CoA", "H2O"],
        product_labels=["decanoate", "Coenzyme A"],
        stoichiometry={"decanoyl-CoA": -1, "H2O": -1, "decanoate": 1, "Coenzyme A": 1},
        kinetics=FakeKinetics(
            kcat=10.0,
            km_per_substrate={"decanoyl-CoA": 0.05},
            compound_smiles={"decanoyl-CoA": _DECANOYL_COA},
        ),
    )


@pytest.fixture
def fresh_record():
    from bees.fired import FIRED

    FIRED.reset()
    yield FIRED
    FIRED.reset()


@pytest.fixture
def production_rules():
    """The global registry, restored to calibrations-off after the test."""
    from bees.rules import load_rules

    rules = load_rules()
    yield rules
    rules.configure_calibrations([])


def _logger(tmp_path):
    from bees.logger import Logger

    return Logger(str(tmp_path), None, 0.0)


# ---------------------------------------------------------------------------
# The switch list
# ---------------------------------------------------------------------------

class TestCalibrationList:
    def test_unknown_name_still_raises(self, production_rules):
        with pytest.raises(ValueError, match="Unknown calibration"):
            production_rules.configure_calibrations(["acp_coa_thermo_substitutio"])

    def test_chain_length_km_is_not_a_calibration(self, production_rules):
        with pytest.raises(ValueError, match="always-on physics law"):
            production_rules.configure_calibrations(["hydrophobic_chain_length_km"])

    @pytest.mark.parametrize("path", FAS_INPUTS, ids=lambda p: p.parent.name)
    def test_fas_inputs_keep_the_fits_and_drop_the_switches(self, path):
        cal = yaml.safe_load(path.read_text())["settings"]["calibrations"]
        for name in FAS_CALIBRATIONS:
            assert name in cal, f"{path.parent.name} must keep {name}"
        for name in REMOVED_SWITCHES:
            assert name not in cal, f"{path.parent.name} must not list {name}"


# ---------------------------------------------------------------------------
# 1. hydrophobic_chain_length_km
# ---------------------------------------------------------------------------

class TestHydrophobicChainLength:
    def test_is_an_always_on_law(self, production_rules):
        rule = production_rules.by_name("hydrophobic_chain_length_km")
        production_rules.configure_calibrations([])
        assert rule.kind == "law"
        assert rule.enabled is True

    def test_scales_an_acyl_km_and_records_it(self, production_rules, fresh_record):
        production_rules.configure_calibrations([])
        rxn = _acyl_coa_reaction()
        production_rules.apply_all([rxn])
        assert rxn.kinetics.km_per_substrate["decanoyl-CoA"] < 0.05
        assert fresh_record.counts()["hydrophobic_chain_length_km"] == 1

    def test_does_not_scale_a_substrate_with_no_acyl_chain(self, production_rules, fresh_record):
        production_rules.configure_calibrations([])
        rxn = FakeReaction(
            stoichiometry={"ethanol": -1, "acetaldehyde": 1},
            kinetics=FakeKinetics(
                kcat=1.0,
                km_per_substrate={"ethanol": 0.2},
                compound_smiles={"ethanol": "CCO"},
            ),
        )
        production_rules.apply_all([rxn])
        assert rxn.kinetics.km_per_substrate["ethanol"] == pytest.approx(0.2)
        assert fresh_record.counts().get("hydrophobic_chain_length_km", 0) == 0


# ---------------------------------------------------------------------------
# 2. acyl-[ACP] -> acyl-CoA thermo substitution and the ACP SMILES rebuild
# ---------------------------------------------------------------------------

class TestAcpCoaSubstitution:
    def test_builds_acyl_coa_and_records_it(self, fresh_record):
        from bees.cofactors import ACYL_CHAIN_SMILES, COA_TAIL
        from bees.substitutor_registry import AcylACPSubstitutor

        sub = AcylACPSubstitutor()
        assert sub.substitute("decanoyl-[ACP]", "CC") == ACYL_CHAIN_SMILES["decanoyl"] + COA_TAIL
        assert sub.substitute("holo-[ACP]", None) == COA_TAIL
        assert fresh_record.counts()["acp_coa_thermo_substitution"] == 2

    def test_user_mapping_wins_and_a_non_acp_label_is_unchanged(self, fresh_record):
        from bees.substitutor_registry import AcylACPSubstitutor

        sub = AcylACPSubstitutor(extra_mappings={"decanoyl-[ACP]": "CCO"})
        assert sub.substitute("decanoyl-[ACP]", "CC") == "CCO"
        assert sub.substitute("decanoyl-CoA", "CC") is None
        assert sub.substitute("notanacyl-[ACP]", "CC") is None
        assert fresh_record.counts().get("acp_coa_thermo_substitution", 0) == 0

    def test_enlarger_builds_the_substitutor(self):
        from types import SimpleNamespace

        from bees.enlarger import IterativeEnlarger

        fake = SimpleNamespace(bees_object=SimpleNamespace(
            settings=SimpleNamespace(calibrations=[], thermo_smiles_substitutions={"decanoyl-[ACP]": "CCO"})))
        sub = IterativeEnlarger._build_substitutor(fake)
        assert sub.substitute("decanoyl-[ACP]", None) == "CCO"
        assert sub.substitute("hexanoyl-[ACP]", None) is not None

    def test_db_loader_rebuilds_a_known_acyl_and_keeps_other_smiles(self, tmp_path, fresh_record):
        from bees.cofactors import ACYL_CHAIN_SMILES, PPANT_HANDLE
        from db.reaction_database import ReactionDatabase

        db = ReactionDatabase(_logger(tmp_path))
        out = db._correct_acp_smiles({
            "decanoyl-[ACP]": "CCCCCCCCCC(=O)S*",
            "ethanol": "CCO",
        })
        assert out["decanoyl-[ACP]"] == ACYL_CHAIN_SMILES["decanoyl"] + PPANT_HANDLE
        assert out["ethanol"] == "CCO"
        assert fresh_record.counts()["acp_coa_thermo_substitution"] == 1


# ---------------------------------------------------------------------------
# 3. [ACP] conserved pool
# ---------------------------------------------------------------------------

class TestAcpPool:
    LABELS = ["holo-[ACP]", "malonyl-[ACP]"]

    def test_default_pools_redistribute_acp(self, fresh_record):
        from bees.conservator import Conservator

        out = Conservator(self.LABELS).clip(np.array([0.5, -0.2]))
        assert out[0] == pytest.approx(0.3) and out[1] == 0.0
        assert fresh_record.counts()["acp_conserved_pool"] == 1

    def test_no_acp_species_leaves_the_pool_idle(self, fresh_record):
        from bees.conservator import Conservator

        out = Conservator(["ethanol", "acetaldehyde"]).clip(np.array([-0.2, 0.4]))
        assert out[0] == 0.0 and out[1] == 0.4
        assert fresh_record.counts().get("acp_conserved_pool", 0) == 0

    def test_depletion_gate_acts_with_the_default_pool(self, fresh_record):
        """The depletion gate acts in the rate, before the Conservator clips the state."""
        from unittest.mock import MagicMock

        from bees.simulator import ODESimulator
        from test_depletion_gate import _acp_model

        logger = MagicMock()
        result = ODESimulator(_acp_model(), logger=logger).simulate(end_time=3000.0)

        assert result.success
        idx = {lab.lower(): i for i, lab in enumerate(result.species_labels)}
        apo = result.y[idx["apo-[acp]"]]
        total = apo + result.y[idx["holo-[acp]"]]
        assert apo[-1] < 1e-5
        np.testing.assert_allclose(total, 0.01, rtol=1e-6)
        assert any("no Km" in str(c) for c in logger.warning.call_args_list)
        assert fresh_record.counts().get("acp_conserved_pool", 0) > 0


# ---------------------------------------------------------------------------
# 4. hand curation of db/ecoli.csv
# ---------------------------------------------------------------------------

COLUMNS = ["Entry", "Entry Name", "Protein aliases", "Sequence", "index", "enzyme",
           "ec_number", "reaction", "stoichiometry", "meta", "compound_smiles"]


def _curation_tables():
    added = []
    for name in ("added_rows_public.csv", "bkms12836_derived_rows.csv"):
        with open(REPO / "db/db_build/ecoli_csv/data" / name, newline="") as f:
            added += list(csv.DictReader(f))
    with open(REPO / "db/db_build/ecoli_csv/data/row_exceptions.csv", newline="") as f:
        exceptions = list(csv.DictReader(f))
    with open(REPO / "db/db_build/ecoli_csv/data/compound_smiles.csv", newline="") as f:
        smiles = {r["name"]: r["smiles"] for r in csv.DictReader(f)}
    return added, exceptions, smiles


def _write_ecoli(tmp_path, name="ecoli.csv"):
    """A three-row ecoli-shaped CSV: one plain row, one added FAS row, one row with an edited cell."""
    added, exceptions, smiles = _curation_tables()
    ex = next(e for e in exceptions if e["field"] == "compound_smiles"
              and e["key"] == "(2R)-2-phosphoglycerate")
    plain = {c: "" for c in COLUMNS}
    plain.update(index="1", enzyme="PlainEnzyme", ec_number="EC 1.1.1.1",
                 reaction="A = B", stoichiometry='{"A": -1, "B": 1}', meta="{}",
                 compound_smiles='{"A": "CCO", "B": "CC=O"}')
    edited = {c: "" for c in COLUMNS}
    edited.update(index=ex["index"], enzyme="Enolase-ish", ec_number="EC 4.2.1.11",
                  reaction="(2R)-2-phosphoglycerate = phosphoenolpyruvate + H2O",
                  stoichiometry='{"(2R)-2-phosphoglycerate": -1, "phosphoenolpyruvate": 1, "H2O": 1}',
                  meta="{}",
                  compound_smiles=json.dumps({"(2R)-2-phosphoglycerate": json.loads(ex["value"])}))
    path = tmp_path / name
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS)
        w.writeheader()
        w.writerow(plain)
        w.writerow({c: added[0][c] for c in COLUMNS})
        w.writerow(edited)
    return path, added[0], ex, smiles


class TestEcoliLoad:
    def test_keeps_an_added_row_and_an_edited_cell(self, tmp_path, fresh_record):
        from db.reaction_database import ReactionDatabase

        path, added, ex, _smiles = _write_ecoli(tmp_path)
        db = ReactionDatabase(_logger(tmp_path))
        assert db.load_from_csv(str(path)) == 3
        reactions = {r.reaction_string for r in db.reactions}
        assert added["reaction"] in reactions
        edited = next(r for r in db.reactions if r.ec_number == "EC 4.2.1.11")
        assert edited.compound_smiles[ex["key"]] == json.loads(ex["value"])
        assert fresh_record.counts().get("ecoli_fas_curation", 0) == 0
        assert fresh_record.notes() == []


# ---------------------------------------------------------------------------
# The fired-rules record
# ---------------------------------------------------------------------------

class TestFiredRecord:
    def test_counts_and_notes(self, fresh_record):
        fresh_record.hit("a")
        fresh_record.hit("a", 2)
        fresh_record.note("n1")
        fresh_record.note("n1")
        assert fresh_record.counts() == {"a": 3}
        assert fresh_record.notes() == ["n1"]
        fresh_record.reset()
        assert fresh_record.counts() == {} and fresh_record.notes() == []

    def test_write(self, tmp_path, fresh_record):
        from bees.fired import write_fired_record

        fresh_record.hit("dgr_irreversibility", 4)
        path = write_fired_record(str(tmp_path), ["x"])
        data = json.loads(Path(path).read_text())
        assert Path(path).name == "fired_rules.json"
        assert data == {"calibrations": ["x"], "fired": {"dgr_irreversibility": 4}, "notes": []}


# ---------------------------------------------------------------------------
# End to end: projects/minimal with calibrations off
# ---------------------------------------------------------------------------

_GLC = "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"
_ATP = ("C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N")
_ADP = "C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)O)O)O)N"
_G6P = "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)OP(=O)(O)O"
_F6P = "C([C@@H]1[C@H]([C@@H]([C@](O1)(CO)O)O)O)OP(=O)(O)O"
_F16BP = "C([C@@H]1[C@H]([C@@H]([C@](O1)(COP(=O)(O)O)O)O)O)OP(=O)(O)O"


def _synthetic_glycolysis_db(path: Path) -> None:
    """Three hand-written rows for the minimal project's three enzymes (no licensed data)."""
    rows = [
        ("Hexokinase", "EC 2.7.1.1", "ATP + beta-D-glucose = ADP + beta-D-glucose 6-phosphate",
         {"ATP": -1, "beta-D-glucose": -1, "ADP": 1, "beta-D-glucose 6-phosphate": 1},
         {"ATP": _ATP, "beta-D-glucose": _GLC, "ADP": _ADP, "beta-D-glucose 6-phosphate": _G6P}),
        ("Glucose-6-phosphate isomerase", "EC 5.3.1.9",
         "beta-D-glucose 6-phosphate = beta-D-fructose 6-phosphate",
         {"beta-D-glucose 6-phosphate": -1, "beta-D-fructose 6-phosphate": 1},
         {"beta-D-glucose 6-phosphate": _G6P, "beta-D-fructose 6-phosphate": _F6P}),
        ("Phosphofructokinase", "EC 2.7.1.11",
         "ATP + beta-D-fructose 6-phosphate = ADP + beta-D-fructose 1,6-bisphosphate",
         {"ATP": -1, "beta-D-fructose 6-phosphate": -1, "ADP": 1,
          "beta-D-fructose 1,6-bisphosphate": 1},
         {"ATP": _ATP, "beta-D-fructose 6-phosphate": _F6P, "ADP": _ADP,
          "beta-D-fructose 1,6-bisphosphate": _F16BP}),
    ]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["index", "enzyme", "ec_number", "reaction",
                                          "stoichiometry", "meta", "compound_smiles"])
        w.writeheader()
        for i, (enz, ec, rxn, st, smi) in enumerate(rows, start=1):
            w.writerow({"index": i, "enzyme": enz, "ec_number": ec, "reaction": rxn,
                        "stoichiometry": json.dumps(st), "meta": json.dumps({"source": "test"}),
                        "compound_smiles": json.dumps(smi)})


class _StubEstimator:
    """Fixed kinetics in place of CatPred, so no model weights load."""

    name = "stub"

    def estimate(self, *, enzyme_sequence, reactant_smiles, inhibitor_smiles=None, ec_number=None):
        from bees.kinetics_estimator import EstimatedKinetics

        return EstimatedKinetics(
            km=0.1, km_per_substrate={k: 0.1 for k in reactant_smiles}, kcat=50.0, source="stub")


def test_minimal_calibrations_off_fires_no_fas_path(tmp_path, monkeypatch, fresh_record):
    import bees.main as bees_main
    import bees.reaction_generator as rg

    data = yaml.safe_load((REPO / "projects" / "minimal" / "input.yml").read_text())
    assert not data["settings"].get("calibrations")
    data["project_directory"] = str(tmp_path / "project")
    data["settings"].update(output_directory=str(tmp_path / "out"), end_time=20.0,
                            time_step=2.0, max_iterations=3, save_simulation_plots=False)
    db_path = tmp_path / "glycolysis.csv"
    _synthetic_glycolysis_db(db_path)
    monkeypatch.setattr(bees_main, "resolve_db_path", lambda *a, **k: str(db_path))
    monkeypatch.setattr(rg, "build_estimator", lambda *a, **k: _StubEstimator())
    # Offline: no eQuilibrator database download (thermo takes the disabled path).
    monkeypatch.setenv("BEES_DISABLE_THERMO", "1")

    result = bees_main.BEES(data).execute()

    assert result["success"], result.get("message")
    on_disk = json.loads((tmp_path / "out" / "fired_rules.json").read_text())
    assert on_disk["fired"] == result["fired_rules"]
    assert on_disk["calibrations"] == []
    # Not vacuous: the always-on laws did run on this model.
    assert on_disk["fired"].get("dgr_irreversibility", 0) + on_disk["fired"].get(
        "haldane_reverse_kcat", 0) > 0
    for name in REMOVED_SWITCHES:
        assert name not in on_disk["fired"], f"{name} fired without an acyl or ACP species"


def test_fired_record_written_when_the_run_raises(tmp_path, monkeypatch, fresh_record):
    import bees.main as bees_main

    data = yaml.safe_load((REPO / "projects" / "minimal" / "input.yml").read_text())
    data["project_directory"] = str(tmp_path / "project")
    data["settings"]["output_directory"] = str(tmp_path / "out")

    def boom(*_a, **_k):
        fresh_record.hit("dgr_irreversibility")
        raise RuntimeError("boom")

    monkeypatch.setattr(bees_main, "resolve_db_path", boom)
    with pytest.raises(RuntimeError, match="boom"):
        bees_main.BEES(data).execute()
    on_disk = json.loads((tmp_path / "out" / "fired_rules.json").read_text())
    assert on_disk["fired"] == {"dgr_irreversibility": 1}
