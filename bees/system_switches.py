"""Calibration switches for system-specific code paths that are not rules.

Each name here is accepted in ``settings.calibrations`` next to the calibration rules
(``bees/rules/calibrations``). A path is on only when its name is listed; an absent key,
``None`` or ``[]`` means off. With every switch off, no path shaped by one biological system
(today: fatty-acid synthesis II in E. coli) acts on another system's input.
"""

from __future__ import annotations

from typing import Any

SYSTEM_SWITCHES: dict[str, str] = {
    "acp_coa_thermo_substitution": (
        "Thermo: acyl-[ACP] labels take the matching acyl-CoA SMILES; the DB loader rebuilds "
        "acyl-[ACP] SMILES from the FAS II acyl tables (bees/cofactors.py)."
    ),
    "acp_conserved_pool": (
        "Conservator: species with [ACP] in the label form one conserved pool, holo-[ACP] donor."
    ),
    "ecoli_fas_curation": (
        "db/ecoli.csv: keep the 54 hand-added FAS rows and the 18 hand-edited cells. Off removes "
        "them; the 14 hand-dropped rows cannot be restored (they need the 2026-04-20 UniProt file)."
    ),
    "kinetics_ec_kcat_scale": (
        "Honour the deprecated settings.kinetics_ec_kcat_scale per-EC kcat multipliers."
    ),
}


def known_calibrations(registry) -> list[str]:
    """Every name ``settings.calibrations`` accepts: calibration rules plus system switches."""
    rules = [r.name for r in registry if getattr(r, "kind", "law") == "calibration"]
    return sorted(set(rules) | set(SYSTEM_SWITCHES))


def calibration_enabled(settings: Any, name: str) -> bool:
    """True when ``name`` is listed in ``settings.calibrations``.

    Raises KeyError for a name that is not a registered system switch, so a misspelt name in
    code cannot silently read as off.
    """
    if name not in SYSTEM_SWITCHES:
        raise KeyError(f"{name!r} is not a registered system switch")
    listed = getattr(settings, "calibrations", None) if settings is not None else None
    return name in (listed or [])
