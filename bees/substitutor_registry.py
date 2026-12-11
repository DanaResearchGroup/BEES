"""
Concrete CompoundSubstitutor implementations for BEES.

This module contains biology-specific SMILES substitution strategies.
The abstract base class (CompoundSubstitutor). It's can be relvent in 
many occasions and each class should be for each occasion.

To add a new substitutor for a different pathway or carrier system:
  1. Maske a new class CompoundSubstitutor here
  2. Import and use it in bees/enlarger.py _build_substitutor()
"""

from typing import Dict, Optional

from bees.thermodynamics import CompoundSubstitutor
from bees.cofactors import ACP_SUFFIX, COA_TAIL, ACYL_CHAIN_SMILES
from bees.fired import FIRED

import logging
logger = logging.getLogger("BEES")


class AcylACPSubstitutor(CompoundSubstitutor):
    """Maps acyl-[ACP] labels to a SMILES eQuilibrator can resolve.

    Justify:
    The ΔG°' of an acyl-ACP thioester reaction equals the ΔG°' of the
    corresponding acyl-CoA reaction — the phosphopantetheine thioester bond
    energy is the same whether the carrier is ACP or CoA; the protein scaffold
    does not contribute to the reaction free energy. This holds for every
    reaction class (transfer, condensation, reduction, dehydration), so the
    acyl-CoA substitution is thermodynamically exact rather than approximate.

    Resolution strategy:
      - For ACP labels (`-[acp]` suffix), the substitutor ALWAYS overrides
        whatever SMILES the caller passed in. Database rows frequently attach
        a truncated phosphopantetheine-only fragment that eQuilibrator cannot
        resolve; replacing it with the full acyl-CoA SMILES (built from
        `ACYL_CHAIN_SMILES[acyl] + COA_TAIL`) makes the look-up succeed.
        Order of preference:
          1. User-supplied explicit override (extra_mappings).
          2. Full acyl-CoA thioester (ACYL_CHAIN_SMILES + COA_TAIL).
          3. None if the acyl fragment is unknown.
      - For non-ACP labels, do nothing (pass through whatever the caller had).

    extra_mappings: label → SMILES dict injected from input YAML field
    `thermo_smiles_substitutions`. Takes precedence over the built-in tables, and applies
    whether or not the ACP path is on.

    acp_to_coa: the calibration switch `acp_coa_thermo_substitution`. Off by default: the
    acyl tables cover FAS II acyl groups only, so the ACP path is a FAS II calibration.
    """

    def __init__(
        self,
        extra_mappings: Optional[Dict[str, str]] = None,
        acp_to_coa: bool = False,
    ):
        self._extra: Dict[str, str] = {
            k.lower().strip(): v
            for k, v in (extra_mappings or {}).items()
        }
        # Calibration switch `acp_coa_thermo_substitution`; off keeps user mappings only.
        self._acp_to_coa = bool(acp_to_coa)

    def substitute(self, label: str, smiles: Optional[str]) -> Optional[str]:
        label_lc = label.lower().strip()

        if label_lc in self._extra:
            return self._extra[label_lc]

        if not self._acp_to_coa or not label_lc.endswith(ACP_SUFFIX):
            return None
        out = self._acp_substitute(label, label_lc, smiles)
        if out is not None:
            FIRED.hit("acp_coa_thermo_substitution")
        return out

    def _acp_substitute(self, label: str, label_lc: str, smiles: Optional[str]) -> Optional[str]:

        acyl = label_lc[: -len(ACP_SUFFIX)]

        # holo-[ACP] (the bare carrier) → free CoA, so the ACP-side scaffold
        # matches the full acyl-CoA we substitute on the other side. Without
        # this, holo-[ACP] keeps its user-supplied phosphopantetheine fragment
        # (no adenine-ribose-ADP) and the reaction is rejected as unbalanced
        # against the full acyl-CoAs.
        if acyl == "holo":
            return COA_TAIL

        chain = ACYL_CHAIN_SMILES.get(acyl)
        if chain is not None:
            if smiles:
                logger.debug(
                    "AcylACPSubstitutor: overriding DB-supplied SMILES for %r "
                    "with acyl-CoA construction (DB form was %r)",
                    label, smiles,
                )
            return chain + COA_TAIL

        logger.debug(
            "AcylACPSubstitutor: no SMILES mapping for acyl group %r (label=%r)",
            acyl, label,
        )
        return None
