"""Record of which rules and system-specific paths fired in a run (name -> count).

One process-wide record, reset by ``BEES.execute`` at the start of a run and written to
``<output_directory>/fired_rules.json`` at its end. Rules are re-applied every enlarger
iteration, so a rule's count is applications summed over iterations, not reactions.
"""

from __future__ import annotations

import json
import os
from collections import Counter
from typing import Iterable, Optional

FIRED_RULES_FILENAME = "fired_rules.json"


class FiredRecord:
    """Counts per fired name, plus de-duplicated notes on what a switch could not do."""

    def __init__(self) -> None:
        self._counts: Counter = Counter()
        self._notes: list[str] = []

    def hit(self, name: str, n: int = 1) -> None:
        if n > 0:
            self._counts[name] += n

    def note(self, text: str) -> None:
        if text not in self._notes:
            self._notes.append(text)

    def reset(self) -> None:
        self._counts.clear()
        self._notes.clear()

    def counts(self) -> dict[str, int]:
        return dict(sorted(self._counts.items()))

    def notes(self) -> list[str]:
        return list(self._notes)


FIRED = FiredRecord()


def write_fired_record(output_directory: str, calibrations: Optional[Iterable[str]]) -> str:
    """Write the record as JSON into ``output_directory``; return the file path."""
    path = os.path.join(output_directory, FIRED_RULES_FILENAME)
    payload = {
        "calibrations": sorted(calibrations or []),
        "fired": FIRED.counts(),
        "notes": FIRED.notes(),
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
    return path
