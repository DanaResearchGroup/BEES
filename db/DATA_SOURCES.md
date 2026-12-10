# Data sources and licences

The BEES code is MIT licensed. The data it is built from is not: each source keeps its own
terms. `db/db.csv` and `db/ecoli.csv` are not stored in this repository; rebuild them with
`python db/rebuild_databases.py` (see the README, "Database").

| Source | Used for | Version | Downloaded | Terms |
|---|---|---|---|---|
| UniProtKB, proteome UP000000625 (E. coli K-12) | proteins, sequences, EC numbers, catalytic activities in `ecoli.csv` | 2026-04-20 download (UniProt release 2026_01 was current) | 2026-04-20 | [CC BY 4.0](https://www.uniprot.org/help/license) |
| Rhea (through UniProt's catalytic activity field) | reaction equations | as contained in that UniProt download | 2026-04-20 | [CC BY 4.0](https://www.rhea-db.org/help/license-disclaimer) |
| ECMDB 2.0 (Sajed et al. 2016) | compound names and SMILES labelled `ECMDB` | JSON download, file dated 2015-09-19 | early 2026 (exact day not recorded) | [ECMDB terms](https://ecmdb.ca/about): freely available; commercial use and re-distribution need the authors' permission |
| PubChem (Kim et al.) | SMILES labelled `PUBCHEM` and `DB_CSV`; structures that `fetch_smiles.py` adds to a rebuilt `db.csv` | PUG REST name search | not recorded (in the project by 2026-05-05); for a rebuild, the day you run it | [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) and [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/): NCBI adds no restriction; individual contributors may |
| ChEBI | 4 SMILES labelled `CHEBI_SCOPED` and 3 manual corrections | not recorded; corrections taken from the ChEBI data in a local eQuilibrator install | corrections 2026-11-03; others not recorded | [CC BY 4.0](https://www.ebi.ac.uk/chebi/about) |
| BKMS-react (Lang et al. 2011) | all of `db.csv`; record 12836, from which 14 TesA rows of `ecoli.csv` are generalised | release 2023.1, `Reactions_BKMS.tar.gz` | 2026-01-06 | [BKMS-react licence](https://bkms.brenda-enzymes.org/license.php): no redistribution or inclusion in other databases without a licence |

## BKMS-react

No BKMS-react file is distributed here. **You download BKMS-react yourself** (the rebuild
script fetches it from the official site on your behalf), **and your use of it is subject
to the BKMS-react licence.**

## ECMDB

Compound names and SMILES taken from ECMDB, including those in `db/db_build/ecoli_csv/data/`
and in the input files, are subject to the ECMDB terms above and not to the MIT licence of
this repository.

## Source files

| File | md5 |
|---|---|
| `Reactions_BKMS.tar.gz` | `b52f26e2ee6b3b44e925857e5401a9da` |
| `uniprot_UP000000625_2026_04_20.tsv.gz` | `d1c2c24fb568c0e00833ef0bb441cbf5` |

The UniProt file cannot be downloaded again from UniProt (its content changes between
releases). The snapshot is licensed under CC BY 4.0. The file is part of the accompanying dataset,
[10.5281/zenodo.24947126](https://doi.org/10.5281/zenodo.24947126); the link works once
the dataset record is published.
