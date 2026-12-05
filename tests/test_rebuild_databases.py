#!/usr/bin/env python3

"""The database rebuild script: source checks, content hashes and the BKMS-derived rows."""

import importlib.util
import json
from pathlib import Path
from unittest.mock import patch

import pytest

DB = Path(__file__).resolve().parents[1] / "db"
spec = importlib.util.spec_from_file_location("rebuild_databases", DB / "rebuild_databases.py")
rebuild = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rebuild)

COLUMNS = ["reaction", "meta", "compound_smiles"]


def _row(meta, smiles='{"a": "O"}', reaction="a = b"):
    return {"reaction": reaction, "meta": meta, "compound_smiles": smiles}


def test_content_hash_ignores_json_layout_but_not_values():
    first = rebuild.content_hash([_row('{"x": 1, "y": 2}')], COLUMNS)
    assert rebuild.content_hash([_row('{"y":2,"x":1}')], COLUMNS) == first
    assert rebuild.content_hash([_row('{"x": 1, "y": 3}')], COLUMNS) != first
    assert rebuild.content_hash([_row('{"x": 1, "y": 2}', reaction="a = c")], COLUMNS) != first


def test_content_hash_can_leave_a_column_out():
    a = _row("{}", smiles="")
    b = _row("{}", smiles='{"a": "O"}')
    assert rebuild.content_hash([a], COLUMNS) != rebuild.content_hash([b], COLUMNS)
    short = ["reaction", "meta"]
    assert rebuild.content_hash([a], short) == rebuild.content_hash([b], short)


def test_wrong_md5_stops(tmp_path):
    path = tmp_path / "file.gz"
    path.write_bytes(b"not the source file")
    with pytest.raises(SystemExit, match="md5"):
        rebuild.check_md5(path, rebuild.BKMS_MD5)


class _Page:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return b"<html>Please accept the terms</html>"


def test_download_that_returns_a_page_stops_with_manual_steps(tmp_path):
    dest = tmp_path / "Reactions_BKMS.tar.gz"
    with patch.object(rebuild.urllib.request, "urlopen", return_value=_Page()):
        with pytest.raises(SystemExit) as stop:
            rebuild.download_bkms(dest)
    message = str(stop.value)
    assert rebuild.BKMS_PAGE in message and str(dest) in message
    assert not dest.exists()


def test_derived_rows_carry_no_bkms_text_until_filled():
    ecoli = rebuild.load_module("build_ecoli_csv", DB / "db_build/ecoli_csv/build_ecoli_csv.py")
    stored = ecoli.read_table("bkms12836_derived_rows.csv")
    assert len(stored) == 14
    assert all(ecoli.BKMS_PLACEHOLDER in row["meta"] for row in stored)
    filled = ecoli.added_rows('X "quoted" = Y')
    assert len(filled) == 54
    texts = [row["meta"] for row in filled if "12836" in row["meta"]]
    assert len(texts) == 14
    for text in texts:
        assert ecoli.BKMS_PLACEHOLDER not in text
        meta = json.loads(text)
        anchor = meta.get("inferred_from") or meta["chain_expansion"]["anchor"]
        assert 'X "quoted" = Y' in anchor.values()


fetch = rebuild.load_module("fetch_smiles", DB / "db_build/db_csv/fetch_smiles.py")


def _db(tmp_path):
    path = tmp_path / "db.csv"
    path.write_text(
        'ec_number,stoichiometry,meta\n'
        'EC 2.7.1.1,"{""ATP"": -1, ""ADP"": 1}","{""source"": ""BKMS-react""}"\n'
        'EC 1.1.1.1,"{""ethanol"": -1}","{""source"": ""BKMS-react""}"\n'
    )
    return path


@pytest.mark.parametrize("ecs", [["2.7.1.1"], ["EC 2.7.1.1"]])
def test_compound_names_can_be_limited_to_ec_numbers(tmp_path, ecs):
    assert fetch.compound_names(_db(tmp_path), ecs) == ["ADP", "ATP"]


def test_compound_names_without_filter_or_with_unknown_ec(tmp_path):
    assert fetch.compound_names(_db(tmp_path)) == ["ADP", "ATP", "ethanol"]
    with pytest.raises(SystemExit, match="9.9.9.9"):
        fetch.compound_names(_db(tmp_path), ["9.9.9.9"])


def test_server_failure_is_not_remembered_as_not_found():
    cache = {}
    error = fetch.HTTPError("u", 503, "busy", None, None)
    with patch.object(fetch, "urlopen", side_effect=error), patch.object(fetch.time, "sleep"):
        with pytest.raises(fetch.LookupFailed):
            fetch.lookup("ATP", cache, timeout=1.0, pause=0.0)
    assert cache == {}
    missing = fetch.HTTPError("u", 404, "no", None, None)
    with patch.object(fetch, "urlopen", side_effect=missing), patch.object(fetch.time, "sleep"):
        assert fetch.lookup("ATP", cache, timeout=1.0, pause=0.0)["smiles"] == ""
    assert cache == {"ATP": None}


def test_partial_smiles_table_is_reported_not_rejected():
    rows = [_row("{}", smiles='{"a": "O"}')]
    same = rebuild.smiles_report(rows, COLUMNS, rebuild.content_hash(rows, COLUMNS))
    other = rebuild.smiles_report(rows, COLUMNS, "0" * 64)
    assert "match" in same and "differ" not in same
    assert "differ" in other


def test_smiles_table_that_was_asked_for_must_exist(tmp_path):
    with pytest.raises(SystemExit, match="not found"):
        rebuild.smiles_path(tmp_path / "missing.csv")
    assert rebuild.smiles_path(None) == rebuild.DEFAULT_SMILES
