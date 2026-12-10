#!/usr/bin/env python3
"""Rebuild db/db.csv and db/ecoli.csv from the original downloads and check their content.

Sources (neither is stored in this repository, see db/DATA_SOURCES.md):
  BKMS-react release 2023.1, Reactions_BKMS.tar.gz. Downloaded by this script from the
      official site; the download and your use of it are subject to the BKMS-react license.
  UniProt proteome UP000000625, 2026-04-20 download (CC BY 4.0). UniProt changes between
      releases, so use the file distributed with the thesis data set.

usage: python db/rebuild_databases.py [--uniprot FILE] [--bkms FILE] [--smiles FILE] [--out DIR]

The check is on content (JSON cells compared as data), not on the bytes of the CSV files.
Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import urllib.request
from pathlib import Path

csv.field_size_limit(10**9)

DB = Path(__file__).resolve().parent
RAW = DB / "db_build" / "raw"

BKMS_URL = "https://bkms.brenda-enzymes.org/download/Reactions_BKMS.tar.gz"
BKMS_PAGE = "https://bkms.brenda-enzymes.org/download.php"
BKMS_LICENSE = "https://bkms.brenda-enzymes.org/license.php"
BKMS_FILE = "Reactions_BKMS.tar.gz"
BKMS_MD5 = "b52f26e2ee6b3b44e925857e5401a9da"
UNIPROT_FILE = "uniprot_UP000000625_2026_04_20.tsv.gz"
UNIPROT_MD5 = "d1c2c24fb568c0e00833ef0bb441cbf5"

# Content hashes (content_hash below) of the databases used for the thesis.
ECOLI_CONTENT = "40530efecea07f8420643ecf17fc63cd4c8ac8091038fdde9ffefc794e7c6bea"
DB_CONTENT_NO_SMILES = "ef47c57a85afa0e305da65240d6c967cbd9ba0daf372e198681451b9c523ccac"
DB_CONTENT = "4183d5168f0cd825edc1bd51b3f891b9e2a5c26f6b1721077e0d3254ca98c000"

JSON_COLUMNS = {"stoichiometry", "meta", "compound_smiles"}
DEFAULT_SMILES = DB / "db_build/db_csv/data/compound_smiles.csv"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def content_hash(rows: list[dict], columns: list[str]) -> str:
    """SHA-256 over the cells of ``columns``, row by row; JSON cells are normalised first."""
    digest = hashlib.sha256()
    for row in rows:
        cells = []
        for column in columns:
            value = row.get(column) or ""
            if column in JSON_COLUMNS and value:
                value = json.dumps(json.loads(value), sort_keys=True, ensure_ascii=False,
                                   separators=(",", ":"))
            cells.append(value)
        digest.update(json.dumps(cells, ensure_ascii=False).encode("utf-8") + b"\n")
    return digest.hexdigest()


def check_md5(path: Path, expected: str) -> None:
    found = hashlib.md5(path.read_bytes()).hexdigest()
    if found != expected:
        raise SystemExit(f"{path}: md5 {found}, expected {expected}. This is not the file the "
                         "thesis databases were built from.")


def _manual(dest: Path, reason: str) -> SystemExit:
    return SystemExit(
        f"Could not download BKMS-react automatically: {reason}\n"
        f"1. Open {BKMS_PAGE} and read the license ({BKMS_LICENSE}).\n"
        f"2. Download {BKMS_FILE} (release 2023.1) yourself.\n"
        f"3. Save it as {dest} and run this script again."
    )


def download_bkms(dest: Path) -> None:
    print(f"Downloading {BKMS_URL}\nUse of this file is subject to the BKMS-react license: {BKMS_LICENSE}")
    request = urllib.request.Request(BKMS_URL, headers={"User-Agent": "BEES-database-rebuild"})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            data = response.read()
    except OSError as exc:
        raise _manual(dest, str(exc)) from exc
    if data[:2] != b"\x1f\x8b":
        raise _manual(dest, "the site did not return the archive (it may ask for registration "
                            "or acceptance of terms)")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)


def _read_csv(data: bytes) -> list[dict]:
    return list(csv.DictReader(io.StringIO(data.decode("utf-8"), newline="")))


def _write_checked(path: Path, data: bytes, checks: list[tuple[str, list[str], str]]) -> None:
    rows = _read_csv(data)
    for label, columns, expected in checks:
        found = content_hash(rows, columns)
        if found != expected:
            rejected = path.with_suffix(".rejected.csv")
            rejected.write_bytes(data)
            raise SystemExit(f"{path.name}: {label} differs (content hash {found}, expected "
                             f"{expected}). Written to {rejected} for inspection.")
        print(f"{path.name}: {label} matches the thesis database ({len(rows)} rows)")
    path.write_bytes(data)


def smiles_path(asked: Path | None) -> Path:
    """The SMILES table to use. A table named on the command line must exist."""
    if asked is None:
        return DEFAULT_SMILES
    if not asked.is_file():
        raise SystemExit(f"SMILES table not found: {asked}")
    return asked


def smiles_report(rows: list[dict], columns: list[str], expected: str) -> str:
    """Compare db.csv including SMILES with the thesis database. SMILES never fail the build."""
    if content_hash(rows, columns) == expected:
        return "db.csv: content with SMILES matches the thesis database"
    return ("db.csv: the SMILES differ from the thesis database (partial table or another "
            "source); the reaction content was checked above")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--uniprot", type=Path, default=RAW / UNIPROT_FILE)
    parser.add_argument("--bkms", type=Path, default=RAW / BKMS_FILE,
                        help="downloaded here when the file does not exist")
    parser.add_argument("--smiles", type=Path,
                        help="compound SMILES table for db.csv (name,smiles); may cover only some "
                             "compounds. See db_build/db_csv/fetch_smiles.py")
    parser.add_argument("--out", type=Path, default=DB, help="output directory (default: db/)")
    args = parser.parse_args()
    table = smiles_path(args.smiles)

    if not args.uniprot.is_file():
        raise SystemExit(f"UniProt file not found: {args.uniprot}\nGet {UNIPROT_FILE} from the "
                         "thesis data set (see db/DATA_SOURCES.md) and save it there.")
    check_md5(args.uniprot, UNIPROT_MD5)
    if not args.bkms.is_file():
        download_bkms(args.bkms)
    check_md5(args.bkms, BKMS_MD5)
    args.out.mkdir(parents=True, exist_ok=True)

    ecoli = load_module("build_ecoli_csv", DB / "db_build/ecoli_csv/build_ecoli_csv.py")
    tables = ecoli.load_tables(ecoli.read_bkms_reaction(args.bkms))
    data = ecoli.to_csv_bytes(ecoli.build(tables, args.uniprot))
    _write_checked(args.out / "ecoli.csv", data, [("content", ecoli.COLUMNS, ECOLI_CONTENT)])

    general = load_module("build_db_csv", DB / "db_build/db_csv/build_db_csv.py")
    smiles = general.load_smiles(table)
    rows = [r for r in (general.bkms_to_db_row(b, smiles) for b in general.read_bkms(args.bkms))
            if r is not None]
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=general.COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    without = [c for c in general.COLUMNS if c != "compound_smiles"]
    data = buffer.getvalue().encode("utf-8")
    _write_checked(args.out / "db.csv", data, [("reaction content", without, DB_CONTENT_NO_SMILES)])
    if smiles:
        print(smiles_report(_read_csv(data), general.COLUMNS, DB_CONTENT))


if __name__ == "__main__":
    main()
