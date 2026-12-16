"""Tests for bees/local_env.py: the import-time loader of local settings.

The module is loaded by file path, as BEES.py loads it, so that the heavy
``bees`` package __init__ does not run. Every test builds its own files in a
temporary folder and passes its own environment mapping; none touches
``os.environ`` or the repository's own local files.
"""

import importlib.util
import os
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = REPO_ROOT / "bees" / "local_env.py"
ENV_FILE = ".env.bees"
YAML_FILE = "bees.local.yaml"


def _load_module():
    spec = importlib.util.spec_from_file_location("bees_local_env_under_test", MODULE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def local_env():
    return _load_module()


def _write(root: Path, name: str, text: str) -> None:
    (root / name).write_text(text)


def test_process_value_survives_the_load(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_CHECKPOINT_BASE=/from/env-file\n")
    _write(tmp_path, YAML_FILE, "CATPRED_CHECKPOINT_BASE: /from/yaml\n")
    environ = {"CATPRED_CHECKPOINT_BASE": "/from/process"}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_CHECKPOINT_BASE"] == "/from/process"


def test_local_yaml_wins_over_env_file(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_CHECKPOINT_BASE=/from/env-file\nCATPRED_DIR=/env/dir\n")
    _write(tmp_path, YAML_FILE, "CATPRED_CHECKPOINT_BASE: /from/yaml\nCATPRED_DIR: /yaml/dir\n")
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_CHECKPOINT_BASE"] == "/from/yaml"
    assert environ["CATPRED_DIR"] == "/yaml/dir"


def test_env_file_still_supplies_other_keys(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_CONDA_ENV=catpred_x\nCATPRED_DIR=/env/dir\n")
    _write(tmp_path, YAML_FILE, "CATPRED_DIR: /yaml/dir\n")
    environ = {"UNRELATED": "1"}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_CONDA_ENV"] == "catpred_x"
    assert environ["CATPRED_DIR"] == "/yaml/dir"
    assert environ["UNRELATED"] == "1"


def test_env_file_parsing_rules_kept(local_env, tmp_path):
    _write(
        tmp_path,
        ENV_FILE,
        "# a comment\n"
        "\n"
        "export A_EXPORTED=/a\n"
        'B_DOUBLE="/b c"\n'
        "C_SINGLE='/c'\n"
        "  D_SPACED = /d\n"
        "not a pair\n"
        "E_PLAIN=/e=f\n",
    )
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["A_EXPORTED"] == "/a"
    assert environ["B_DOUBLE"] == "/b c"
    assert environ["C_SINGLE"] == "/c"
    assert environ["E_PLAIN"] == "/e=f"
    # The old regex needs KEY= with no space before '='; such lines stay ignored.
    assert "D_SPACED" not in environ


def test_empty_process_value_is_kept(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_DIR=/env/dir\n")
    environ = {"CATPRED_DIR": ""}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_DIR"] == ""


def test_no_files_changes_nothing(local_env, tmp_path):
    environ = {"X": "1"}
    assert local_env.load_local_env(tmp_path, environ) == []
    assert environ == {"X": "1"}


def test_returns_names_of_keys_set(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_DIR=/env/dir\nCATPRED_CONDA_ENV=c\n")
    _write(tmp_path, YAML_FILE, "CATPRED_CHECKPOINT_BASE: /y\n")
    environ = {"CATPRED_CONDA_ENV": "keep"}
    applied = local_env.load_local_env(tmp_path, environ)
    assert sorted(applied) == ["CATPRED_CHECKPOINT_BASE", "CATPRED_DIR"]


@pytest.mark.parametrize(
    "text",
    [
        "CATPRED_DIR: [unclosed\n",  # malformed YAML
        "- CATPRED_DIR\n",  # top level is not a mapping
        "SOME_API_KEY: abc\n",  # key outside the allowlist
        "CATPRED_DIR: 42\n",  # value is not a string
        "CATPRED_DIR: {a: b}\n",  # value is not a string
    ],
)
def test_bad_local_yaml_refuses(local_env, tmp_path, text):
    _write(tmp_path, YAML_FILE, text)
    environ = {}
    with pytest.raises(ValueError) as info:
        local_env.load_local_env(tmp_path, environ)
    assert YAML_FILE in str(info.value)
    assert "abc" not in str(info.value)  # never echo values
    assert environ == {}


def test_empty_local_yaml_is_allowed(local_env, tmp_path):
    _write(tmp_path, YAML_FILE, "# only comments\n")
    environ = {}
    assert local_env.load_local_env(tmp_path, environ) == []


def test_null_yaml_value_is_unset(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, "CATPRED_DIR=/env/dir\n")
    _write(tmp_path, YAML_FILE, "CATPRED_DIR:\n")
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_DIR"] == "/env/dir"


def test_yaml_tilde_expands(local_env, tmp_path):
    _write(tmp_path, YAML_FILE, "CATPRED_CHECKPOINT_BASE: ~/ckpt\n")
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_CHECKPOINT_BASE"] == os.path.expanduser("~/ckpt")


def test_example_file_matches_allowlist(local_env, tmp_path):
    example = REPO_ROOT / "bees.local.example.yaml"
    text = example.read_text()
    # Uncomment every "# KEY: value" line, then load it as a real config.
    lines = [ln[2:] if ln.startswith("# ") and ":" in ln and ln[2:3].isupper() else ln
             for ln in text.splitlines()]
    _write(tmp_path, YAML_FILE, "\n".join(lines) + "\n")
    environ = {}
    applied = local_env.load_local_env(tmp_path, environ)
    assert "CATPRED_CHECKPOINT_BASE" in applied
    assert "CATPRED_DIR" in applied
    assert set(applied) <= set(local_env.LOCAL_YAML_KEYS)


def test_bees_py_uses_the_module():
    source = (REPO_ROOT / "BEES.py").read_text()
    assert "load_local_env(" in source
    assert "os.environ[key] = val" not in source
    # The load must run before any bees module is imported.
    assert source.index("load_local_env(") < source.index("import bees.common")


def test_empty_yaml_string_overrides_env_file_interpreter(local_env, tmp_path):
    # CatPredEstimator uses conda run when CATPRED_PYTHON is empty, so an explicit ""
    # in bees.local.yaml is how a user picks conda run over the installed interpreter.
    _write(tmp_path, ENV_FILE, 'export CATPRED_PYTHON="/env/catpred/bin/python"\n')
    _write(tmp_path, YAML_FILE, 'CATPRED_PYTHON: ""\n')
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_PYTHON"] == ""


def test_null_yaml_interpreter_keeps_env_file_value(local_env, tmp_path):
    _write(tmp_path, ENV_FILE, 'export CATPRED_PYTHON="/env/catpred/bin/python"\n')
    _write(tmp_path, YAML_FILE, "CATPRED_PYTHON:\n")
    environ = {}
    local_env.load_local_env(tmp_path, environ)
    assert environ["CATPRED_PYTHON"] == "/env/catpred/bin/python"
