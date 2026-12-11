"""Load local settings into the process environment at import time.

Two optional files at the repository root feed the environment:

- ``bees.local.yaml``: a plain, non-secret config for local paths
  (see ``bees.local.example.yaml``). Only the keys in ``LOCAL_YAML_KEYS``
  are accepted.
- ``.env.bees``: the ``KEY=value`` file that ``make install`` writes.

Precedence, highest first: the process environment, then
``bees.local.yaml``, then ``.env.bees``. A key already present in the
environment (even as an empty string) is never overwritten.

BEES.py loads this file by path, before any ``bees`` module is imported,
because ``bees/__init__.py`` imports modules that read these variables at
class-definition time. Keep this module free of heavy imports.
"""

import os
import re
from typing import Dict, List, MutableMapping, Union

import yaml

ENV_FILE_NAME = ".env.bees"
LOCAL_YAML_NAME = "bees.local.yaml"

# Non-secret path settings that bees.local.yaml may set.
LOCAL_YAML_KEYS = (
    "CATPRED_CHECKPOINT_BASE",
    "CATPRED_DIR",
    "CATPRED_PYTHON",
    "CATPRED_CONDA_BIN",
    "BEES_CATPRED_CACHE",
    "BEES_THERMO_CACHE",
)

_ENV_LINE = re.compile(r"^(?:export\s+)?([A-Za-z_][A-Za-z0-9_]*)=(.*)$")


def _read_env_file(path: str) -> Dict[str, str]:
    """Parse a ``KEY=value`` file: skip blank and ``#`` lines, allow an
    ``export`` prefix, strip one pair of matching outer quotes."""
    values: Dict[str, str] = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            m = _ENV_LINE.match(line)
            if not m:
                continue
            key, val = m.group(1), m.group(2).strip()
            if (val.startswith('"') and val.endswith('"')) or (
                val.startswith("'") and val.endswith("'")
            ):
                val = val[1:-1]
            values[key] = val
    return values


def _read_local_yaml(path: str) -> Dict[str, str]:
    """Parse bees.local.yaml. Refuse anything but a mapping of allowlisted
    keys to strings; a null value means "not set". Errors name the file
    and the key, never the value."""
    try:
        with open(path) as f:
            data = yaml.safe_load(f)
    except yaml.YAMLError as exc:
        raise ValueError(f"{path}: not valid YAML ({type(exc).__name__})") from None
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"{path}: top level must be a mapping of KEY: value")
    values: Dict[str, str] = {}
    for key, val in data.items():
        if key not in LOCAL_YAML_KEYS:
            raise ValueError(
                f"{path}: key {key!r} is not allowed; allowed keys: {', '.join(LOCAL_YAML_KEYS)}"
            )
        if val is None:
            continue
        if not isinstance(val, str):
            raise ValueError(f"{path}: value of {key} must be a string path")
        values[key] = os.path.expanduser(val)
    return values


def load_local_env(
    repo_root: Union[str, "os.PathLike[str]"],
    environ: MutableMapping[str, str],
) -> List[str]:
    """Fill ``environ`` from the local files under ``repo_root``.

    Only keys absent from ``environ`` are set. Returns the names of the
    keys that were set.
    """
    root = os.fspath(repo_root)
    merged: Dict[str, str] = {}
    env_file = os.path.join(root, ENV_FILE_NAME)
    if os.path.isfile(env_file):
        merged.update(_read_env_file(env_file))
    local_yaml = os.path.join(root, LOCAL_YAML_NAME)
    if os.path.isfile(local_yaml):
        merged.update(_read_local_yaml(local_yaml))
    applied: List[str] = []
    for key, val in merged.items():
        if key not in environ:
            environ[key] = val
            applied.append(key)
    return applied
