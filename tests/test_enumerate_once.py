#!/usr/bin/env python3

"""The enumerate-once control must never report a network it did not finish expanding."""

import importlib.util
import os
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "projects" / "fattyAcidSynthesis"
spec = importlib.util.spec_from_file_location("enumerate_once", SCRIPTS / "enumerate_once.py")
enumerate_once = importlib.util.module_from_spec(spec)
with patch.dict(os.environ), patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    spec.loader.exec_module(enumerate_once)  # the script loads .env.bees on import


def _chain(length):
    """s0 -> s1 -> ... -> s<length>: one new species per round."""
    def products(batch):
        return [f"s{int(label[1:]) + 1}" for label in batch if int(label[1:]) < length]
    return products


def test_expansion_runs_until_no_new_species():
    assert enumerate_once.expand(["s0"], _chain(3), max_rounds=10) == 4


def test_expansion_that_just_fits_the_cap_is_complete():
    assert enumerate_once.expand(["s0"], _chain(3), max_rounds=4) == 4


def test_unfinished_expansion_stops_the_run():
    with pytest.raises(SystemExit, match="s3"):
        enumerate_once.expand(["s0"], _chain(5), max_rounds=3)
