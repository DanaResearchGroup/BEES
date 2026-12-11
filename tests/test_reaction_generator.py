"""Tests for ReactionGenerator and GeneratedReaction."""

from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from bees.reaction_generator import GeneratedReaction, ReactionGenerator
from bees.reaction_template import ECClass, ReactionTemplate


def _make_template(ec_class=ECClass.TRANSFERASE):
    return ReactionTemplate(
        template_type="phosphorylation",
        ec_class=ec_class,
    )


class TestGeneratedReaction:
    def test_repr(self):
        rxn = GeneratedReaction(
            enzyme_label="Hexokinase",
            substrate_label="Glucose",
            ec_number="EC 2.7.1.1",
            template=_make_template(),
            kinetics=None,
            reactant_labels=["Glucose", "ATP"],
            product_labels=["Glucose-6P", "ADP"],
            stoichiometry={"Glucose": -1, "ATP": -1, "Glucose-6P": 1, "ADP": 1},
        )
        s = repr(rxn)
        assert "Glucose" in s
        assert "ATP" in s
        assert "Glucose-6P" in s
        assert "ADP" in s


class TestReactionGenerator:
    def test_warns_when_estimation_on_without_estimator(self):
        bees_obj = SimpleNamespace(settings=SimpleNamespace(estimate_kinetics=True, kinetics_estimator=None))
        logger = MagicMock()
        gen = ReactionGenerator(bees_obj, logger, "/tmp/out")
        gen.ensure_estimator_initialized()
        assert gen.kinetics_estimator is None
        assert "no kinetics_estimator" in logger.warning.call_args.args[0]

    def test_structureless_species_not_merged_through_generic_class(self):
        """Species without SMILES unify via synonym groups, never via an 'a/an' class."""
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        labels = ["acetyl-CoA", "malonyl-CoA", "hexanoyl-CoA"]  # all in "an acyl-CoA"
        assert [gen._register_species_label(lab) for lab in labels] == labels
        assert gen._register_species_label("ATP") == "ATP"
        assert gen._register_species_label("adenosine triphosphate") == "ATP"

    def test_check_heavy_atom_balance_balanced(self):
        """Stoichiometry is balanced if total heavy atoms on both sides match."""
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")

        smiles_map = {
            "A": "CCO",  # 3 heavy atoms
            "B": "CCO",  # 3 heavy atoms
        }

        gen._resolve_smiles_for_compound = MagicMock(  # type: ignore[method-assign]
            side_effect=lambda compound_label, kinetic_data, substrate_label: smiles_map.get(compound_label)
        )

        stoich = {"A": -1, "B": 1}
        assert gen._check_heavy_atom_balance(stoich, kinetic_data=None, substrate_label="A") is True

    def test_check_heavy_atom_balance_unbalanced(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")

        smiles_map = {
            "A": "CCO",  # 3
            "B": "CC",  # 2
        }
        gen._resolve_smiles_for_compound = MagicMock(  # type: ignore[method-assign]
            side_effect=lambda compound_label, kinetic_data, substrate_label: smiles_map.get(compound_label)
        )

        stoich = {"A": -1, "B": 1}
        assert gen._check_heavy_atom_balance(stoich, kinetic_data=None, substrate_label="A") is False

    def test_check_heavy_atom_balance_missing_smiles_returns_none(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        gen._resolve_smiles_for_compound = MagicMock(return_value=None)  # type: ignore[method-assign]

        stoich = {"A": -1, "B": 1}
        assert gen._check_heavy_atom_balance(stoich, kinetic_data=None, substrate_label="A") is None

    def test_acp_carrier_not_merged_with_free_small_molecule(self):
        """A carrier and a free molecule stay distinct even when the structure is the same."""
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        arm = "CC(C)(COP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCS"
        assert gen._register_species_label("holo-[ACP]", smiles=arm) == "holo-[ACP]"
        assert gen._register_species_label("(R)-4'-phosphopantetheine", smiles=arm) == "(R)-4'-phosphopantetheine"
        gen2 = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        assert gen2._register_species_label("(R)-4'-phosphopantetheine", smiles=arm) == "(R)-4'-phosphopantetheine"
        assert gen2._register_species_label("holo-[ACP]", smiles=arm) == "holo-[ACP]"

    def test_acp_names_must_balance_and_are_not_silently_skipped(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        balanced = {
            "holo-[ACP]": -1,
            "Water": -1,
            "apo-[ACP]": 1,
            "(R)-4'-phosphopantetheine": 1,
            "H(+)": 1,
        }
        assert gen._check_heavy_atom_balance(balanced, kinetic_data=None, substrate_label="holo-[ACP]") is True
        assert gen.logger.warning.called

        dropped = {"H2O": -1, "apo-[ACP]": 1, "H(+)": 1}
        gen.logger.warning.reset_mock()
        assert gen._check_heavy_atom_balance(dropped, kinetic_data=None, substrate_label="H2O") is False
        assert gen.logger.warning.called

    def test_carrier_detected_in_both_database_spellings(self):
        from bees.reaction_generator import _is_carrier_bound

        for label in ("holo-[ACP]", "holo-[acp]", "holo-[acyl-carrier protein]",
                      "malonyl-[acyl-carrier protein]", "an [acyl-carrier protein]"):
            assert _is_carrier_bound(label) is True, label
        for label in ("(R)-4'-phosphopantetheine", "Water", "Malonyl-CoA"):
            assert _is_carrier_bound(label) is False, label

    def test_both_carrier_spellings_with_same_structure_unify(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        arm = "CC(C)(COP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCS"
        first = gen._register_species_label("holo-[ACP]", smiles=arm)
        second = gen._register_species_label("holo-[acyl-carrier protein]", smiles=arm)
        assert second == first

    def test_mixed_carrier_spellings_still_balance(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        stoich = {
            "malonyl-[acyl-carrier protein]": -1,
            "holo-[ACP]": 1,
            "Water": -1,
            "H(+)": 1,
        }
        assert gen._check_heavy_atom_balance(
            stoich, kinetic_data=None, substrate_label="malonyl-[acyl-carrier protein]"
        ) is True

    def test_free_synonyms_unify_after_a_carrier_took_the_structure_first(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        arm = "CC(C)(COP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCS"
        assert gen._register_species_label("holo-[ACP]", smiles=arm) == "holo-[ACP]"
        free = gen._register_species_label("(R)-4'-phosphopantetheine", smiles=arm)
        assert free == "(R)-4'-phosphopantetheine"
        # A third label for the free molecule must find the free entry, not the carrier.
        assert gen._register_species_label("4'-phosphopantetheine", smiles=arm) == free

    def test_check_heavy_atom_balance_invalid_coeff_returns_none(self):
        gen = ReactionGenerator(MagicMock(), MagicMock(), "/tmp/out")
        gen._resolve_smiles_for_compound = MagicMock(return_value="CC")  # type: ignore[method-assign]

        stoich = {"A": "not_a_number", "B": 1}
        assert gen._check_heavy_atom_balance(stoich, kinetic_data=None, substrate_label="A") is None


def _make_generator_with_estimator(captured: dict) -> ReactionGenerator:
    bees = MagicMock()
    bees.enzymes = []
    bees.species = []
    bees.settings = MagicMock()
    logger = MagicMock()
    gen = ReactionGenerator(bees, logger, output_directory="/tmp")

    def _estimate(**kwargs):
        captured["reactant_smiles"] = dict(kwargs.get("reactant_smiles") or {})
        est = MagicMock()
        est.km_per_substrate = {lab: 0.05 for lab in captured["reactant_smiles"]}
        est.compound_smiles = dict(captured["reactant_smiles"])
        return est

    gen.kinetics_estimator = MagicMock()
    gen.kinetics_estimator.estimate = _estimate
    return gen


def test_regulatory_cofactor_product_queried_buffered_skipped():
    """CoA gets a reverse Km query; H2O and CO2 do not."""
    captured: dict = {}
    gen = _make_generator_with_estimator(captured)

    rxn = SimpleNamespace(
        enzyme_label="FabD",
        substrate_label="Malonyl-CoA",
        product_labels=["malonyl-[ACP]", "Coenzyme A", "H2O", "Carbon dioxide"],
        stoichiometry={
            "holo-[ACP]": -1,
            "Malonyl-CoA": -1,
            "malonyl-[ACP]": 1,
            "Coenzyme A": 1,
            "H2O": 1,
            "Carbon dioxide": 1,
        },
        ec_number="EC 2.3.1.39",
    )
    smiles_map = {
        "malonyl-[ACP]": "CC(=O)CC(=O)SCCNC(=O)CCNC(=O)C(O)C(C)(C)COP(=O)(O)O",
        "Coenzyme A": (
            "CC(C)(COP(O)(=O)OP(O)(=O)OC[C@H]1O[C@H]([C@H](O)[C@@H]1OP(O)(O)=O)"
            "N1C=NC2=C1N=CN=C2N)C(O)C(=O)NCCC(=O)NCCS"
        ),
        "H2O": "O",
        "Carbon dioxide": "O=C=O",
    }

    product_kms, _ = gen._lookup_product_kms_via_reverse_query(
        reaction=rxn,
        stoich=rxn.stoichiometry,
        ec_numbers_to_try=["EC 2.3.1.39"],
        temp_range=None,
        ph_range=None,
        provided_species_labels_lc=set(),
        enzyme_sequence="MKT",
        smiles_map=smiles_map,
        substitutor=None,
    )

    queried = set(captured.get("reactant_smiles", {}))
    assert "Coenzyme A" in queried
    assert "malonyl-[ACP]" in queried
    assert "H2O" not in queried
    assert "Carbon dioxide" not in queried
    assert "Coenzyme A" in product_kms
    assert "H2O" not in product_kms


def test_nadp_product_queried_for_fabg_like():
    """NADP (regulatory) is queried; H+ (buffered) is not."""
    captured: dict = {}
    gen = _make_generator_with_estimator(captured)
    rxn = SimpleNamespace(
        enzyme_label="FabG",
        substrate_label="3-oxobutanoyl-[ACP]",
        product_labels=["(3R)-hydroxybutanoyl-[ACP]", "NADP"],
        stoichiometry={
            "3-oxobutanoyl-[ACP]": -1,
            "NADPH": -1,
            "H+": -1,
            "(3R)-hydroxybutanoyl-[ACP]": 1,
            "NADP": 1,
        },
        ec_number="EC 1.1.1.100",
    )
    smiles_map = {
        "(3R)-hydroxybutanoyl-[ACP]": "CC(O)CC(=O)S",
        "NADP": (
            "NC(=O)C1=C[N+](=CC=C1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC("
            "N3C=NC4=C(N)N=CN=C43)C(OP(=O)(O)O)C2O)C(O)C1O"
        ),
        "H+": "[H+]",
    }
    product_kms, _ = gen._lookup_product_kms_via_reverse_query(
        reaction=rxn,
        stoich=rxn.stoichiometry,
        ec_numbers_to_try=["EC 1.1.1.100"],
        temp_range=None,
        ph_range=None,
        provided_species_labels_lc=set(),
        enzyme_sequence="MNF",
        smiles_map=smiles_map,
        substitutor=None,
    )
    assert "NADP" in captured["reactant_smiles"]
    assert "H+" not in captured["reactant_smiles"]
    assert product_kms.get("NADP", 0) > 0


# ---------------------------------------------------------------------------
# Generic (Rhea class) database rows against the real E. coli database
# ---------------------------------------------------------------------------

def _ecoli_generator(tmp_path, species_labels):
    import os

    import bees.common as common
    from bees.logger import Logger

    ecoli_csv = os.path.join(common.BEES_PATH, "db", "ecoli.csv")
    if not os.path.isfile(ecoli_csv):
        pytest.skip("db/ecoli.csv not built (see db/db_build/ecoli_csv/REBUILD_INSTRUCTIONS.md)")

    ontology = common.load_and_invert_ontology(os.path.join(common.BEES_PATH, "db", "ontology.yaml"))
    bees = SimpleNamespace(
        species=[SimpleNamespace(label=lab, smiles=None) for lab in species_labels],
        enzymes=[],
        environment=SimpleNamespace(temperature=None, pH=None),
        settings=SimpleNamespace(
            estimate_kinetics=False, smiles_mode="auto",
            # The FAS II database as the FAS inputs load it.
            calibrations=["ecoli_fas_curation", "acp_coa_thermo_substitution"],
        ),
    )
    gen = ReactionGenerator(bees, Logger(str(tmp_path), None, 0.0), str(tmp_path))
    gen.load_kinetic_database(ecoli_csv, ontology=ontology)
    gen.logger = MagicMock()
    return gen


def test_generic_row_is_skipped_not_collapsed(tmp_path):
    """FadA EC 2.3.1.16 is stored as 'an acyl-CoA + Acetyl-CoA -> a 3-oxoacyl-CoA + CoA'.

    Acetyl-CoA matches the generic slot by design, but the slot is never instantiated:
    canonicalization merged both reactants into {'Acetyl-CoA': -2} and kept the
    structureless class 'a 3-oxoacyl-CoA' as a product. The row must be skipped instead.
    """
    gen = _ecoli_generator(tmp_path, ["Acetyl-CoA", "Coenzyme A"])
    enzyme = SimpleNamespace(label="FadA", ecnumber="EC 2.3.1.16", amino_acid_sequence=None)
    available = {"acetyl-coa", "an acyl-coa", "coenzyme a", "a 3-oxoacyl-coa"}
    rxns = gen._generate_reactions(
        enzyme, SimpleNamespace(label="Acetyl-CoA", smiles=None),
        available_species_labels_lc=available, provided_species_labels_lc=set(),
    )
    assert rxns == []
    logged = " ".join(str(c) for c in gen.logger.debug.call_args_list)
    assert "an acyl-CoA" in logged and "placeholder" in logged
    # The skipped row must not leave the class name registered as an alias of a real species.
    assert gen._canonicalize_species_label("Acetyl-CoA", None, "Acetyl-CoA") == "Acetyl-CoA"


def test_concrete_alias_matched_row_still_generates(tmp_path):
    """A concrete row reached through an ACP naming permutation is kept."""
    gen = _ecoli_generator(tmp_path, ["NADPH"])
    enzyme = SimpleNamespace(label="FabG", ecnumber="EC 1.1.1.100", amino_acid_sequence=None)
    substrate = "3-oxo-(5Z)-dodecenoyl-[ACP]"  # stored as (5Z)-3-oxododecenoyl-[ACP]
    rxns = gen._generate_reactions(
        enzyme, SimpleNamespace(label=substrate, smiles=None),
        available_species_labels_lc={"nadph", "h+", "h(+)", substrate.lower(), "(5z)-3-oxododecenoyl-[acp]"},
        provided_species_labels_lc=set(),
    )
    assert rxns
    assert all(c in (-1, 1) for r in rxns for c in r.stoichiometry.values())
    assert not any(lab.lower().startswith(("a ", "an ")) for r in rxns for lab in r.stoichiometry)


def test_reactions_summary_uses_stable_reaction_ids(tmp_path):
    """With reaction_id_by_sig, summary numbers match the SBML ids, not list position."""
    from bees.reaction_generator import reaction_signature

    def _rxn(enz, a, b):
        return GeneratedReaction(
            enzyme_label=enz, substrate_label=a, ec_number="EC 2.7.1.1",
            template=_make_template(), kinetics=None,
            reactant_labels=[a], product_labels=[b], stoichiometry={a: -1, b: 1},
        )

    r_late, r_early = _rxn("E1", "A", "B"), _rxn("E2", "B", "C")
    bees_obj = MagicMock()
    bees_obj.project = "p"
    gen = ReactionGenerator(bees_obj, MagicMock(), str(tmp_path))
    gen.reactions = [r_late, r_early]
    ids = {reaction_signature(r_late): 7, reaction_signature(r_early): 3}

    with open(gen.export_reactions_summary(
        core_rxn_ids={id(r_late), id(r_early)}, reaction_id_by_sig=ids,
    )) as summary_file:
        text = summary_file.read()

    assert text.index("Reaction 3:\n  Enzyme: E2") < text.index("Reaction 7:\n  Enzyme: E1")
    assert "Reaction 1:" not in text and "Reaction 2:" not in text
    assert "Consumed in reaction(s): R7" in text  # A is consumed only by E1


def _rows(*pairs):
    return [SimpleNamespace(reaction_string=r) for r in pairs]


def test_pure_translocation_rule():
    """X(out) on one side and X(in) on the other is a membrane move, not chemistry."""
    pump, pump_merged, symport = _rows(
        "K(+)(out) + Adenosine triphosphate + Water = K(+)(in) + ADP + Phosphate + H(+)",
        "putrescine(out) + Adenosine triphosphate + Water = putrescine(in) + ADP + Phosphate + H(+)",
        "lactose(out) + H(+)(out) = lactose(in) + H(+)(in)",
    )
    assert ReactionGenerator._is_pure_translocation(pump)
    assert ReactionGenerator._is_pure_translocation(pump_merged)  # stoichiometry keys lost their tags
    assert ReactionGenerator._is_pure_translocation(symport)


def test_translocation_rule_keeps_real_chemistry():
    # PTS: the sugar changes (mannitol -> mannitol 1-phosphate), so it is a reaction.
    pts, plain, one_sided, empty, pntab = _rows(
        "N(pros)-phospho-L-histidyl-[protein] + D-mannitol(out) = D-mannitol 1-phosphate(in) + L-histidyl-[protein]",
        "Adenosine triphosphate + D-glucose = ADP + D-glucose 6-phosphate + H(+)",
        "ATP + Water = ADP + Phosphate(in)",
        "",
        # Transhydrogenase (PntAB, EC 7.1.1.1): a proton moves, but NADPH -> NADH is real chemistry.
        "NAD(+) + NADPH + H(+)(in) = NADH + NADP(+) + H(+)(out)",
    )
    for row in (pts, plain, one_sided, empty, pntab):
        assert not ReactionGenerator._is_pure_translocation(row)
    assert not ReactionGenerator._is_pure_translocation(SimpleNamespace())  # no reaction_string at all


def test_translocation_row_is_skipped_and_counted(tmp_path):
    """KdpB EC 7.2.2.6 (K+ pump) used to collapse to 'ATP + H2O -> ADP + Pi + H+'."""
    gen = _ecoli_generator(tmp_path, ["Adenosine triphosphate", "Water"])
    enzyme = SimpleNamespace(label="KdpB", ecnumber="EC 7.2.2.6", amino_acid_sequence=None)
    rxns = gen._generate_reactions(
        enzyme, SimpleNamespace(label="K(+)(out)", smiles=None),
        available_species_labels_lc={"k(+)(out)", "adenosine triphosphate", "water", "k(+)(in)"},
        provided_species_labels_lc=set(),
    )
    assert rxns == []
    assert len(gen._translocation_rows_skipped) >= 1
    gen.log_translocation_summary()
    assert "pure-translocation" in str(gen.logger.info.call_args)
