"""Calibration switch `ecoli_fas_curation`: the hand curation of db/ecoli.csv.

db/ecoli.csv is UniProt rows plus hand curation for fatty-acid synthesis II
(db/db_build/ecoli_csv/REBUILD_INSTRUCTIONS.md, "Hand curation"). With the switch off, the
loader removes the 54 hand-added rows and reverts the hand-edited cells to the values the
build's per-name tables give. The 14 hand-dropped rows cannot be restored: their content exists
only in the 2026-04-20 UniProt file, which is not shipped.

The curation tables are read through the build script's own ``load_tables`` (standard library
only), so the build and this filter share one reader.
"""

from __future__ import annotations

import importlib.util
import json
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Tuple

ECOLI_DB_FILENAME = "ecoli.csv"
_BUILD_SCRIPT = Path(__file__).resolve().parent / "db_build" / "ecoli_csv" / "build_ecoli_csv.py"

DROPPED_ROWS_NOTE = (
    "ecoli_fas_curation off: the 14 hand-dropped db/ecoli.csv rows are not restored "
    "(they need the 2026-04-20 UniProt file)"
)


def is_ecoli_db(csv_path: str) -> bool:
    return Path(csv_path).name == ECOLI_DB_FILENAME


@lru_cache(maxsize=1)
def _tables() -> Dict[str, Any]:
    spec = importlib.util.spec_from_file_location("_bees_build_ecoli_csv", _BUILD_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # The BKMS record text only fills the `meta` cells of the 14 TesA rows derived from it;
    # this switch keys rows on index, ec_number and reaction, so it needs no BKMS file.
    return module.load_tables(bkms_reaction="")


def _added_keys() -> set:
    return {(r["index"], r["ec_number"], r["reaction"]) for r in _tables()["added"]}


def _row_key(row: Dict[str, Any]) -> Tuple[str, str, str]:
    return (
        (row.get("index") or "").strip(),
        (row.get("ec_number") or "").strip(),
        (row.get("reaction") or "").strip(),
    )


def _revert_cells(row: Dict[str, Any], exceptions: List[Dict[str, str]]) -> Dict[str, Any]:
    """Revert the engine-read cells (compound_smiles) to the per-name table value.

    The other edited cells (compound_smiles_source and meta keys) are provenance only; the
    engine does not read them, so they are left as they are.
    """
    smiles_table = _tables()["smiles"]
    try:
        smiles = json.loads(row.get("compound_smiles") or "{}")
    except json.JSONDecodeError:
        return row
    try:
        stoich = json.loads(row.get("stoichiometry") or "{}")
    except json.JSONDecodeError:
        stoich = {}
    for ex in exceptions:
        if ex["field"] != "compound_smiles":
            continue
        name = ex["key"]
        if name in stoich and name in smiles_table:
            smiles[name] = smiles_table[name]
        else:
            smiles.pop(name, None)
    out = dict(row)
    out["compound_smiles"] = json.dumps(smiles, ensure_ascii=False)
    return out


def apply_curation_switch(
    rows: List[Dict[str, Any]], enabled: bool
) -> Tuple[List[Dict[str, Any]], int]:
    """Return (rows to load, number of curated rows in the file).

    ``enabled`` keeps every row as written. Off removes hand-added rows and reverts
    hand-edited cells. A row is curated when it is an added row or carries an edited cell.
    """
    added = _added_keys()
    exceptions: Dict[str, List[Dict[str, str]]] = _tables()["exceptions"]
    added_rows = 0
    edited_rows = 0
    out: List[Dict[str, Any]] = []
    for row in rows:
        key = _row_key(row)
        if key in added:
            added_rows += 1
            if enabled:
                out.append(row)
            continue
        row_ex = exceptions.get(key[0])
        if row_ex and any(e["field"] == "compound_smiles" for e in row_ex):
            edited_rows += 1
            out.append(row if enabled else _revert_cells(row, row_ex))
            continue
        out.append(row)
    return out, added_rows + edited_rows
