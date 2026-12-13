"""Calibration switch `ecoli_fas_curation`: the hand curation of db/ecoli.csv.

db/ecoli.csv is UniProt rows plus hand curation for fatty-acid synthesis II
(db/db_build/ecoli_csv/REBUILD_INSTRUCTIONS.md, "Hand curation"). With the switch off, the
loader removes the 54 hand-added rows and reverts the hand-edited cells that still hold their
curated value to the values the build's per-name tables give; a cell edited since the build is
left as written and logged. The 14 hand-dropped rows cannot be restored: their content exists
only in the 2026-04-20 UniProt file, which is not shipped.

The curation tables are read through the build script's own ``load_tables`` (standard library
only), so the build and this filter share one reader.
"""

from __future__ import annotations

import importlib.util
import json
import logging
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Tuple

ECOLI_DB_FILENAME = "ecoli.csv"
_LOG = logging.getLogger("BEES")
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


def _holds_curated(smiles: Dict[str, Any], ex: Dict[str, str]) -> bool:
    """True when the cell still holds the value the exceptions table records as curated.

    An empty table value means the build dropped the entry, so the entry must be absent.
    """
    if not ex["value"]:
        return ex["key"] not in smiles
    return ex["key"] in smiles and smiles[ex["key"]] == json.loads(ex["value"])


def _held_exceptions(
    row: Dict[str, Any], exceptions: List[Dict[str, str]]
) -> Tuple[Dict[str, Any], List[Dict[str, str]]]:
    """Return (parsed compound_smiles, the compound_smiles exceptions the row still holds).

    A cell that differs from its curated value was edited after the build; it is left as
    written and named once in the run log (row index and compound name, no SMILES text).
    """
    smiles_ex = [ex for ex in exceptions if ex["field"] == "compound_smiles"]
    try:
        smiles = json.loads(row.get("compound_smiles") or "{}")
    except json.JSONDecodeError:
        smiles = None
    held = []
    for ex in smiles_ex:
        if isinstance(smiles, dict) and _holds_curated(smiles, ex):
            held.append(ex)
        else:
            _LOG.warning(
                f"{ECOLI_DB_FILENAME} row index {ex['index']}: the compound_smiles cell of "
                f"{ex['key']!r} differs from its hand-curated value; left as written and not "
                f"counted as curated."
            )
    return smiles, held


def _revert_cells(
    row: Dict[str, Any], smiles: Dict[str, Any], held: List[Dict[str, str]]
) -> Dict[str, Any]:
    """Revert the held compound_smiles entries to the per-name table value.

    The other edited cells (compound_smiles_source and meta keys) are provenance only; the
    engine does not read them, so they are left as they are.
    """
    smiles_table = _tables()["smiles"]
    smiles = dict(smiles)
    try:
        stoich = json.loads(row.get("stoichiometry") or "{}")
    except json.JSONDecodeError:
        stoich = {}
    for ex in held:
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

    ``enabled`` keeps every row as written. Off removes hand-added rows and reverts the
    hand-edited cells that still hold their curated value. A row is curated when it is an added
    row or carries at least one such cell.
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
        smiles, held = _held_exceptions(row, exceptions.get(key[0], []))
        if held:
            edited_rows += 1
            out.append(row if enabled else _revert_cells(row, smiles, held))
            continue
        out.append(row)
    return out, added_rows + edited_rows
