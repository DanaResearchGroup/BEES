"""
Concentration projection for conserved pools in ODE state vectors.

When stiff integrators produce small negative concentrations, naively clipping
to zero can inject phantom mass into conserved pools. This module redistributes
deficits onto configured donor species where possible.
"""

import logging
from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np

from bees.fired import FIRED


# A raw concentration below -this (mM) is not solver round-off; clipping it adds mass.
SIGNIFICANT_NEGATIVE_MM = 1e-6


@dataclass(frozen=True)
class ConservedPool:
    """One conserved pool with a donor species that absorbs deficits."""

    name: str
    donor_lc: str
    count: Callable[[str], int]


# The FAS II acyl-carrier pool; on only with the calibration switch `acp_conserved_pool`.
ACP_POOL = ConservedPool("[ACP]", "holo-[acp]", lambda lc: lc.count("[acp]"))

DEFAULT_CONSERVED_POOLS: Tuple[ConservedPool, ...] = (
    ConservedPool(
        "CoA",
        "coenzyme a",
        lambda lc: (
            1
            if (lc == "coenzyme a" or lc.endswith("-coa") or lc.endswith(" coa"))
            else 0
        ),
    ),
    ConservedPool("NADP+/H", "nadp", lambda lc: 1 if lc in ("nadp", "nadph") else 0),
    ConservedPool("NAD+/H", "nad", lambda lc: 1 if lc in ("nad", "nadh") else 0),
)


def conserved_pools(acp: bool = False) -> Tuple[ConservedPool, ...]:
    """The default pools, plus the [ACP] pool when the `acp_conserved_pool` switch is on."""
    return ((ACP_POOL,) if acp else ()) + DEFAULT_CONSERVED_POOLS


@dataclass
class _ResolvedPool:
    """Precomputed indices for one pool at fixed species order."""

    pool_items: List[Tuple[int, int]]
    donor_idx: Optional[int]


class Conservator:
    """
    Project concentration vectors to nonnegative values while conserving
    configured pools where possible.

    Species not in any configured pool are simply clipped to zero if negative.
    """

    def __init__(
        self,
        species_labels: Sequence[str],
        pools: Sequence[ConservedPool] = DEFAULT_CONSERVED_POOLS,
        logger=None,
    ):
        self._logger = logger or logging.getLogger(__name__)
        self._warned: set = set()
        self._labels_lc = [lab.lower().strip() for lab in species_labels]
        self._n_sp = len(self._labels_lc)
        self._resolved: List[_ResolvedPool] = []

        for pool in pools:
            pool_items = [
                (i, pool.count(lc))
                for i, lc in enumerate(self._labels_lc)
                if pool.count(lc) > 0
            ]
            if not pool_items:
                continue
            if pool is ACP_POOL:
                FIRED.hit("acp_conserved_pool")
            donor_idx = next(
                (i for i, lc in enumerate(self._labels_lc) if lc == pool.donor_lc),
                None,
            )
            self._resolved.append(
                _ResolvedPool(pool_items=pool_items, donor_idx=donor_idx)
            )

    def _warn_negative(self, y: np.ndarray) -> None:
        """Warn once per species about a clearly negative raw concentration."""
        if y.size == 0:
            return
        lowest = np.min(y, axis=1)
        for idx in np.flatnonzero(lowest < -SIGNIFICANT_NEGATIVE_MM):
            if idx in self._warned:
                continue
            self._warned.add(idx)
            self._logger.warning(
                f"ODE state: {self._labels_lc[idx]} reached {lowest[idx]:.3e} mM before "
                "clipping; check its rate laws, conserved pools may be off"
            )

    def clip(self, y: np.ndarray) -> np.ndarray:
        """Clip negatives; redistribute pool deficits to donors."""
        y_arr = np.asarray(y, dtype=float)
        if y_arr.shape[0] != self._n_sp:
            raise ValueError(
                f"y length {y_arr.shape[0]} != species count {self._n_sp}"
            )
        return self.clip_2d(y_arr[:, None])[:, 0]

    def clip_2d(self, y: np.ndarray) -> np.ndarray:
        """Apply :meth:`clip` to every column of ``y`` (shape n_species x n_time)."""
        y = np.asarray(y, dtype=float)
        if y.ndim == 1:
            return self.clip(y)

        if y.shape[0] != self._n_sp:
            raise ValueError(
                f"y rows {y.shape[0]} != species count {self._n_sp}"
            )

        self._warn_negative(y)
        y_out = np.maximum(y, 0.0)

        for resolved in self._resolved:
            donor_idx = resolved.donor_idx
            if donor_idx is None:
                continue
            total_deficits = np.zeros(y.shape[1], dtype=np.float64)
            for idx, n_count in resolved.pool_items:
                if idx == donor_idx:
                    continue
                total_deficits += np.where(y[idx] < 0.0, -y[idx] * n_count, 0.0)
            donor_row = np.maximum(0.0, y[donor_idx])
            y_out[donor_idx, :] = np.maximum(0.0, donor_row - total_deficits)

        return y_out
