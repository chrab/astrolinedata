"""Metadata files written next to each converted isotopologue.

* ``<name>.json``: full metadata (provenance, conversion settings, references)
* ``<name>.kv``:   the few values a Fortran code needs, as ``key = value`` lines
"""

from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path

from ._version import __version__
from .species import Isotopologue, hitran_style_formula

#: metadata schema version, bump when the layout changes incompatibly
SCHEMA_VERSION = 1


def now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _hitran_formula(iso: Isotopologue) -> str | None:
    """Formula in HITRAN style: HITRAN's own string, derived from the iso slug otherwise."""
    if iso.database == "hitran" and iso.formula:
        return iso.formula
    try:
        return hitran_style_formula(iso.iso_slug)
    except ValueError:
        return None


def base_metadata(iso: Isotopologue) -> dict:
    """Metadata fields common to all databases."""
    meta: dict = {
        "schema_version": SCHEMA_VERSION,
        "created": now_iso(),
        "astrolinedata_version": __version__,
        "database": iso.database,
        "dataset": iso.dataset,
        "database_version": iso.version,
        "molecule": iso.molecule,
        "isotopologue": iso.iso_slug,
        "formula": iso.formula,
        "formula_hitran": _hitran_formula(iso),
        "mass": iso.mass,
        "abundance": iso.abundance,
        "g_i": iso.g_i,
    }
    if iso.global_id is not None:
        meta["hitran_ids"] = {
            "mol_id": iso.mol_id,
            "local_iso_id": iso.local_iso_id,
            "global_id": iso.global_id,
            "afgl": iso.afgl,
        }
    return meta


def write_metadata(path: str | os.PathLike, meta: dict) -> None:
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def read_metadata(path: str | os.PathLike) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _kv_value(value) -> str:
    if isinstance(value, bool):
        return "T" if value else "F"
    if value is None:
        return "-1"
    if isinstance(value, float):
        return repr(value)
    return str(value)


#: keys of the .kv file; unknown numeric values are written as -1
KV_KEYS = (
    "database",
    "dataset",
    "molecule",
    "isotopologue",
    "mass",
    "abundance",
    "g_i",
    "abundance_scaled",
    "n_lines",
    "pf_tmin",
    "pf_tmax",
)


def write_kv(path: str | os.PathLike, meta: dict) -> None:
    """Write the Fortran-friendly ``key = value`` file."""
    pf = meta.get("partition_function", {})
    values = {
        "database": meta.get("database"),
        "dataset": meta.get("dataset"),
        "molecule": meta.get("molecule"),
        "isotopologue": meta.get("isotopologue"),
        "mass": meta.get("mass"),
        "abundance": meta.get("abundance"),
        "g_i": meta.get("g_i"),
        "abundance_scaled": bool(meta.get("abundance_scaled", False)),
        "n_lines": meta.get("n_lines"),
        "pf_tmin": pf.get("tmin"),
        "pf_tmax": pf.get("tmax"),
    }
    lines = [
        "# astrolinedata metadata for Fortran readers (key = value; -1 = unknown)",
        "# full metadata: the .json file with the same name",
    ]
    lines += [f"{key} = {_kv_value(values[key])}" for key in KV_KEYS]
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii", errors="replace")


def read_kv(path: str | os.PathLike) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in Path(path).read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        out[key.strip()] = value.strip()
    return out
