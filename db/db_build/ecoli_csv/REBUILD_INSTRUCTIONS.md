# Rebuild `db/ecoli.csv` (BEES E. coli K-12 reaction database)

`build_ecoli_csv.py` rebuilds `db/ecoli.csv` from the 2026-04-20 UniProt download plus the
curation tables in `data/`. The normal way to run it is `python db/rebuild_databases.py`
(see the README, "Database"), which also checks the content. Sources and licences:
[DATA_SOURCES.md](../../DATA_SOURCES.md).

The 14 TesA rows generalised from BKMS-react record 12836 are in
`data/bkms12836_derived_rows.csv`. The record's own text is a placeholder there and is read
from your BKMS download at build time. The other 40 hand-added rows are in
`data/added_rows_public.csv`.

## What the build does
1. **UniProt** (the 2026-04-20 TSV):
   - Gives one row per catalytic-activity reaction. The EC number is the inline `EC=`, else
     the protein's single EC, else ECs written in the protein name; multi-EC reactions get
     one row per EC.
   - Removes EC numbers from the protein name and moves synonyms in parentheses to
     `Protein aliases`.
   - Skips reactions without an EC number or a parseable equation.
2. **ECMDB names**:
   - Compounds that match ECMDB (2015) are renamed to the ECMDB name in the stoichiometry,
     and also inside the reaction text (word-boundary replacement, longest names first).
   - This is why some names are capitalised differently in different reactions.
3. **SMILES**: taken per compound name from `data/compound_smiles.csv`, with the source
   label from `data/smiles_source_labels.csv`.
4. **Hand curation** (recorded in git between 2026-05 and 2026-11; see "Provenance of the tables"):
   - 70 short enzyme names (FabA, FabZ, TesA, ...).
   - 14 dropped rows: 8 FabA dehydration rows, the generic TesA acyl-CoA row, and 5 SurE
     rows under EC 3.6.1.11 (removed in commit `02624a2`, 2026-11-17).
   - 54 added FAS rows: 38 chain-length rows inferred from generic UniProt reactions,
     12 from BKMS, 2 unsaturated-termination rows and 2 extra UniProt-style rows.
   - 18 single cells (`row_exceptions.csv`).

   At run time this curation is the calibration switch `ecoli_fas_curation`
   (`db/ecoli_curation.py`), on only when named in `settings.calibrations`. Off, the loader
   removes the 54 added rows and reverts the 9 edited `compound_smiles` cells to the per-name
   table values; the other 9 edited cells are provenance the engine does not read. A
   `compound_smiles` cell is reverted, and its row counted as curated, only while it still holds
   the value `row_exceptions.csv` records; a cell edited since the build is left as written and
   named in the run log. The 14 dropped rows are not restored: their content exists only in the
   2026-04-20 UniProt file.
5. **Ordering**: the released file orders some JSON keys in a fixed way that the script
   reproduces: compound names sorted case-insensitively; ACP-proxy entries in order of
   appearance in the reaction, with `malonyl-[ACP]` last.

## Files
| File | Content |
|---|---|
| `build_ecoli_csv.py` | the build (`--uniprot` = the UniProt TSV, `--bkms` = your BKMS download) |
| `data/ecmdb_name_map.csv` | 414 UniProt names -> ECMDB name (exact name, short alias list, or name without bracketed parts; case-insensitive) |
| `data/compound_smiles.csv`, `data/smiles_source_labels.csv` | per-name SMILES and source label (ECMDB, DB_CSV, PUBCHEM, ACP_PPANT_PROXY, HARDCODED, CHEBI_SCOPED, CORRECTED_DOUBLE_BOND, manual fix 2026-11, NOT_FOUND, N_A); ACP proxy provenance in the last column |
| `data/enzyme_names.csv`, `data/dropped_rows.csv`, `data/added_rows_public.csv`, `data/bkms12836_derived_rows.csv`, `data/row_exceptions.csv` | hand curation (rows keyed by position in the 2026-04-20 UniProt file) |
| `lookup_smiles.py` | the SMILES lookup method (generic -> hard-coded -> ECMDB -> db.csv -> PubChem); not needed for the build. Needs `ecmdb.json` (not shipped, see below), the UniProt TSV (`--uniprot`) and `../db_csv/` (for its SMILES table and PubChem helper). Offline it agrees with the frozen table for 406/417 ECMDB, 370/381 DB_CSV and all HARDCODED/N_A names; `--pubchem` adds the PubChem tier |
| `extract_tables.py` | one-time script that cut the data tables out of the released file (needs `ecmdb.json`, the UniProt TSV and the released `ecoli.csv`) |
| `audit_curation.py` | checks every curation entry against the git history of `db/ecoli.csv` (needs a BEES clone) |

`ecmdb.json` (for `lookup_smiles.py` and `extract_tables.py` only, not for the build) is the
ECMDB 2015 JSON download: https://ecmdb.ca/downloads

## Provenance of the tables
The SMILES and curation tables were cut from the released file, so on their own they only
restate it. `audit_curation.py --repo <BEES clone>` checks each curation entry against git
independently. Result on 2026-11-09:
- Every entry first appears in a real commit of `db/ecoli.csv`.
- 70 enzyme names, 14 exceptions and 1 dropped row date from the first commit (`1f5b83fd`, 2026-05-05).
- 52 added rows: `2c0e0ac6` (2026-07-28). 2 added rows: `bc4e1ee8` (2026-10-07).
- 8 dropped rows and 4 exceptions: `a329b35a` (2026-08-17).
- 5 dropped SurE rows: `02624a2` (2026-11-17).
- In the added-row tables, `row_number` values are positions in the released file. They were
  re-based on 2026-11-20 after the SurE removal (each added row moved up 5 places).

2026-11-20: the last two rows of `db/ecoli.csv` had Windows (CRLF) line endings; they were
changed to LF. No cell changed.

## Data sources and licences
| Source | Used for | Terms |
|---|---|---|
| UniProtKB (UP000000625, 2026-04-20) | proteins, reactions, EC numbers (not in this repository) | CC BY 4.0; cite The UniProt Consortium |
| ECMDB 2015 (Sajed et al. 2016, NAR; https://ecmdb.ca/downloads) | compound names (`ecmdb_name_map.csv`) and SMILES labelled ECMDB | free for academic use with citation; check ECMDB terms before commercial use |
| PubChem (https://pubchem.ncbi.nlm.nih.gov) | SMILES labelled PUBCHEM and DB_CSV (via db.csv) | NCBI public data; cite Kim et al. (PubChem) |
| ChEBI | 4 SMILES labelled CHEBI_SCOPED, 3 of the 5 manual fixes | CC BY 4.0 |
| BKMS-react | 12 added rows inferred from BKMS reactions (`bkms_chainlength_inferred`) | BKMS licence (https://bkms.brenda-enzymes.org/license.php); same permission question as db.csv |

## Known data issues (kept, because the paper used this file)
- 39 SMILES entries (35 rows, 9 compounds) have doubled backslashes (`\\`) from an old TSV escape step.
  One of the compounds is (9Z)-octadecenoate (oleate) in the TesA rows, which is part of FAS.
  RDKit reads the same molecule (same InChIKey) with the single or doubled backslash for all
  9 compounds, so the chemistry is unaffected.
- ECMDB ion entries are coarse: Fe(3+) carries the Fe(2+) SMILES, and Zn(2+) is neutral `[Zn]`.
- Wrong ECMDB structures for CMP, CO and two sugar phosphates were fixed on 2026-11-03 (label "manual fix 2026-11").