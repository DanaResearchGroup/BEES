# BEES

**Biochemical Engine for Enzymatic Systems** — build kinetic models of enzymatic reaction networks from a list of species and enzymes.

[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![BEES software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24534931.svg)](https://doi.org/10.5281/zenodo.24534931)

## Contents

- [What BEES does](#what-bees-does)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input YAML](#input-yaml)
- [Output](#output)
- [Configuration](#configuration)
- [Troubleshooting](#troubleshooting)
- [Development](#development)
- [License](#license)

## What BEES does

- Builds biochemical reaction networks from species + enzymes using a local database.
- Estimates missing kinetics (kcat, Km) with the deep-learning model CatPred.
- Computes thermodynamics (ΔG°′, Keq) with equilibrator-api.
- Applies a rules layer after kinetics and thermodynamics: physics corrections always run, system-specific calibrations are optional.
- Grows the network with a flux-based iterative (core–edge) algorithm driven by ODE simulation.
- Exports a reaction summary, tables, plots, flux analysis, and an SBML Level 3 model (`model.xml`).

## Installation

**Prerequisites:** Python 3.12+, Conda. For CatPred: `git` and `wget` (or `curl`) on PATH.

```bash
git clone https://github.com/DanaResearchGroup/BEES.git
cd BEES
make install          # BEES + CatPred
# make install-bees   # BEES only, no CatPred
```

`make install` creates the `bees_env` conda env, clones CatPred into the **parent** directory of BEES (`../CatPred`, `../catpred_pipeline`), downloads pretrained data (~1 GB), and writes `.env.bees` in the BEES root. New CatPred clones use a pinned version. Set `CATPRED_GIT_REF` to use another tag or branch. For an existing clone, check out the desired version manually. BEES loads `.env.bees` automatically (it is gitignored).

## Quick start

```bash
conda activate bees_env
python BEES.py -i projects/minimal/input.yml
```

The examples need the database files in `db/` (not in git). Build them first, see [Database](#database).

| Flag | Meaning |
|------|---------|
| `-i <file>` | Input YAML |
| `-o <dir>` | Output directory |
| `-p <name>` | Project name |
| `-v <level>` | Log level (10/20/30/40/50) |

To build your own model, copy an example (`cp projects/minimal/input.yml my_input.yml`), edit it, and run `python BEES.py -i my_input.yml`.

Examples in `projects/`:

- `minimal/` — first three glycolysis steps, general database.
- `fattyAcidSynthesis/fattyAcidSynthesis_ecoli/` — *E. coli* fatty acid synthesis (FAS II), `ecoli` database.
- `commented/` — annotated template listing every allowed key.
- `example_output/` — sample output files.

## Input YAML

Required top-level blocks: `project`, `species`, `enzymes`, `environment`, `settings`, `database`. Unknown keys are rejected; see `projects/commented/input.yml` for the full key list.

- Each enzyme needs an EC number. The last field may be unknown (`EC 3.1.2.-`); the label must then be the enzyme's name or UniProt entry name in the database, and only that enzyme's rows are used. Enzymes that use CatPred also need `amino_acid_sequence` (uppercase).
- `settings.simulation_mode`:
  - `iterative` — core–edge enlargement + ODE simulation. Needs at least one of `end_time`, `termination_conversion`, or `termination_rate_ratio`.
  - `batch` — reaction discovery only, no kinetics-driven pruning.

## Output

Written to `<project_directory>/output/` (or `settings.output_directory`):

| File | Content |
|------|---------|
| `reactions_summary.txt` | All generated reactions (core and edge) |
| `output.log` | Run log |
| `simulation_profiles.csv` + plots | Concentration time courses |
| `flux_analysis.csv` | Reaction fluxes |
| `core_reactions_species.csv`, `edge_reactions_species.csv` | Final core and edge sets |
| `model.xml` | SBML Level 3 model |

## Configuration

### Database

Set `database.name` to a file in `db/` without `.csv` (`db` = general BKMS-derived set, `ecoli` = *E. coli*). If the file is missing, `missing_policy: error` (default) stops the run; `fallback_with_warning` uses `db/db.csv` instead.

The two database files are generated and not stored in git. Their sources and licences are in [DATA_SOURCES.md](db/DATA_SOURCES.md).

| File | Content |
|---|---|
| `db/db.csv` | general reaction database, 37,119 rows (BKMS-react reactions with an EC number) |
| `db/ecoli.csv` | *E. coli* K-12 reaction database, 2,327 rows |

Build them once after cloning:

1. Save the required April 2026 UniProt snapshot, `uniprot_UP000000625_2026_04_20.tsv.gz`, in `db/db_build/raw/`. The file is part of the accompanying dataset ([10.5281/zenodo.24947126](https://doi.org/10.5281/zenodo.24947126)), whose link works once the dataset record is published. If you already have the snapshot, you can use it to continue.
2. Read the [BKMS-react licence](https://bkms.brenda-enzymes.org/license.php): the next step downloads BKMS-react from its official site, and your use of it is subject to that licence.
3. Run `python db/rebuild_databases.py`. It checks the source files (md5), builds both databases and checks their content against the reference databases. If the site does not serve the file, the script says where to download it and where to put it.

`ecoli.csv` is complete. `db.csv` is built **without compound SMILES**, because the original table is keyed by BKMS compound names and is not distributed. Without SMILES, the `projects/minimal` example (general database) builds only 1 reaction.

To add the structures that `projects/minimal` needs, run these two commands after the step above:

```bash
python db/db_build/db_csv/fetch_smiles.py --db db/db.csv --ec 2.7.1.1 5.3.1.9 2.7.1.11 --out db/db_build/raw/minimal_smiles.csv --cache db/db_build/raw/pubchem_cache.json
python db/rebuild_databases.py --smiles db/db_build/raw/minimal_smiles.csv
```

The structures come from PubChem as it is on the day you run this, so they can change over time; terms of use are in [DATA_SOURCES.md](db/DATA_SOURCES.md). The table is written on your machine and is not part of the repository. `python BEES.py -i projects/minimal/input.yml` should then end with **14 core species and 8 core reactions**; any other numbers mean the structures differ from the ones this was checked with (2026-12-05). For another model, pass its EC numbers to `--ec`; without `--ec` every compound is looked up (about 36,000 names, many hours).

**Future work:** fill the `db.csv` structures from open sources, ChEBI (a fixed release, rel257, CC BY 4.0) first and PubChem as a fallback. A first measurement by exact name found a structure for 28% of the 35,648 compound names with ChEBI alone and an estimated 43% with PubChem added. This step is not implemented.

### Kinetics (CatPred)

```yaml
settings:
  estimate_kinetics: true
  kinetics_estimator: catpred
```

Predictions are cached in `~/.cache/bees/catpred_predictions.pkl`: the first run of a network is slow, later runs skip CatPred. Disable with `BEES_CATPRED_CACHE=off`.

### Thermodynamics (equilibrator-api)

ΔG°′ and Keq are computed at the model's pH, ionic strength, pMg, and temperature. The first run downloads data (hundreds of MB) into `~/.cache/equilibrator`. Set `BEES_DISABLE_THERMO=1` to skip this step (all reactions become irreversible).

If a reaction's thermodynamics can't be computed, `settings.thermo_missing_data_policy` decides: `error` (default) stops the run, `warn_assume_irreversible` logs a warning, `silent_assume_irreversible` does not. Affected reactions are listed at the end of the run.

### Rules and calibrations

```yaml
settings:
  calibrations:
    - fabI_enoyl_reductase_measured_kcat
    - tesa_long_chain_preference
```

With `calibrations` absent or empty, BEES runs neutral: no path shaped by one biological
system acts on another system's input. These paths are shaped by fatty-acid synthesis II
(FAS II) and run only when named in `calibrations` (the FAS inputs name them):

| Name | What it does when named |
|---|---|
| `hydrophobic_chain_length_km` | Scales acyl Kms by chain length (reference chain 2, from the FAS II priors). |
| `acp_coa_thermo_substitution` | Gives acyl-[ACP] labels the acyl-CoA SMILES for thermodynamics, and rebuilds acyl-[ACP] SMILES in the database loader from the FAS II acyl tables. |
| `acp_conserved_pool` | Adds the `[ACP]` conserved pool (donor holo-[ACP]) to the negative-concentration projection. |
| `ecoli_fas_curation` | Keeps the hand curation of `db/ecoli.csv`. Off, the loader removes the 54 hand-added FAS rows and reverts the hand-edited SMILES cells that still hold their curated value (a cell edited since the build is left as written and logged). The 14 hand-dropped rows cannot be restored: they need the 2026-04-20 UniProt file. |
| `kinetics_ec_kcat_scale` | Applies the deprecated `settings.kinetics_ec_kcat_scale` multipliers. Off, they are ignored with a warning. |

Each run writes `fired_rules.json` to its output folder: the enabled calibrations, how many
times each rule or switched path fired, and notes on what a switch could not do. The run
result carries the same counts as `fired_rules`.

## Troubleshooting

**CatPred checkpoints not found (`kcat/`, `km/`).** Set `CATPRED_CHECKPOINT_BASE` to the folder that contains them (usually `../catpred_pipeline/data/pretrained/production`), in `.env.bees` or as an environment variable.

**Installing CatPred by hand (without `make install`).** Clone CatPred next to BEES (`../CatPred`, `../catpred_pipeline`), download and extract the pretrained archive into `catpred_pipeline`, and create the `catpred` conda env. Then set `CATPRED_DIR`, `CATPRED_CHECKPOINT_BASE`, and `CATPRED_CONDA_ENV=catpred` in `.env.bees`.

## Development

```bash
conda activate bees_env
pytest tests/ -v    # or: make test
```

## License

MIT — see [LICENSE](LICENSE).
