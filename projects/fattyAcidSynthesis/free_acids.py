#!/usr/bin/env python3
"""Reaction counts and released free fatty acids of a finished FAS run.

usage: python free_acids.py <project_directory>/output
"""
import csv
import re
import sys
from pathlib import Path

import numpy as np

SATURATED = [
    "butanoate", "hexanoate", "octanoate", "decanoate", "dodecanoate",
    "tetradecanoate", "hexadecanoate", "octadecanoate", "icosanoate",
]
UNSATURATED = [
    "(5z)-dodecenoate", "(7z)-tetradecenoate", "(9z)-hexadecenoate",
    "(11z)-octadecenoate", "(13z)-icosenoate",
]
TIMES_S = (720.0, 3000.0)


def summary_lines(time_s, conc_mM):
    """Total free acid and unsaturated share; ``conc_mM`` maps lower-case label -> series."""
    lines = []
    for t in TIMES_S:
        found = {a: 1e3 * float(np.interp(t, time_s, conc_mM[a]))
                 for a in SATURATED + UNSATURATED if a in conc_mM}
        total = sum(found.values())
        unsat = sum(found.get(a, 0.0) for a in UNSATURATED)
        share = 100.0 * unsat / total if total else 0.0
        lines.append(f"free fatty acids at {t:g} s: {total:.3f} uM ({share:.2f}% unsaturated)")
    return lines


def _count_reactions(path):
    return len(re.findall(r"(?m)^\d+,R\d+,", path.read_text())) if path.is_file() else 0


def main(output_dir):
    out = Path(output_dir)
    with (out / "simulation_profiles.csv").open() as handle:
        rows = list(csv.reader(handle))
    header = [name.lower().strip() for name in rows[0]]
    last = max(int(row[0]) for row in rows[1:])
    block = [row for row in rows[1:] if int(row[0]) == last]
    time_s = np.array([float(row[1]) for row in block])
    conc = {header[i]: np.array([float(row[i] or 0.0) for row in block])
            for i in range(2, len(header))}
    print(f"core reactions: {_count_reactions(out / 'core_reactions_species.csv')}")
    print(f"edge reactions: {_count_reactions(out / 'edge_reactions_species.csv')}")
    print("\n".join(summary_lines(time_s, conc)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
