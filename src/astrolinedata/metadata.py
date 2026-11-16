"""Metadata files written next to each converted isotopologue.

This module writes and reads the two metadata files of an isotopologue:

* ``<name>.json``: full metadata (provenance, conversion settings, references)
* ``<name>.kv``: the few values a Fortran code needs, as ``key = value`` lines

The backends build the metadata dict, starting from :func:`base_metadata`.
"""

from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path

from ._version import __version__
from .species import Isotopologue, hitran_style_formula

#: Version of the ``.json`` metadata layout (key ``schema_version``); bumped when the layout
#: changes incompatibly.
SCHEMA_VERSION = 1


def now_iso() -> str:
    """Return the current UTC time as an ISO 8601 string, without microseconds.

    Returns
    -------
    str
        E.g. ``"2026-11-15T12:00:00+00:00"``.
    """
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
    """Return the metadata fields common to all databases.

    Parameters
    ----------
    iso : Isotopologue
        The converted isotopologue.

    Returns
    -------
    dict
        The keys ``schema_version``, ``created`` (current UTC time),
        ``astrolinedata_version``, ``database``, ``dataset``, ``database_version``,
        ``molecule``, ``isotopologue`` (iso slug), ``formula``, ``formula_hitran``,
        ``mass``, ``abundance`` and ``g_i``, plus ``spin_isomer`` if set and ``hitran_ids`` (``mol_id``,
        ``local_iso_id``, ``global_id``, ``afgl``) if ``iso.global_id`` is set. Unknown
        values are None.
    """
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
    if iso.spin_isomer is not None:
        meta["spin_isomer"] = iso.spin_isomer
    if iso.global_id is not None:
        meta["hitran_ids"] = {
            "mol_id": iso.mol_id,
            "local_iso_id": iso.local_iso_id,
            "global_id": iso.global_id,
            "afgl": iso.afgl,
        }
    return meta


def write_metadata(path: str | os.PathLike, meta: dict) -> None:
    """Write a metadata dict to a ``.json`` file.

    The file is written to ``<path>.part`` first and then renamed, so an existing
    file is replaced only by a complete one.

    Parameters
    ----------
    path : str or os.PathLike
        Output ``.json`` file.
    meta : dict
        Metadata; must be JSON-serialisable.
    """
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def read_metadata(path: str | os.PathLike) -> dict:
    """Read a ``.json`` metadata file.

    Parameters
    ----------
    path : str or os.PathLike
        The ``.json`` file.

    Returns
    -------
    dict
        The metadata.

    Raises
    ------
    OSError
        If the file cannot be read.
    ValueError
        If the file is not valid JSON.
    """
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _kv_value(value) -> str:
    """Format one ``.kv`` value: bool as ``T``/``F``, None as ``-1``, float with ``repr``."""
    if isinstance(value, bool):
        return "T" if value else "F"
    if value is None:
        return "-1"
    if isinstance(value, float):
        return repr(value)
    return str(value)


#: Keys of the ``.kv`` file, in the order they are written. Unknown values (None) are written
#: as ``-1``.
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
    "wl_min",
    "wl_max",
    "pf_tmin",
    "pf_tmax",
)


#: Keys of the ``.kv`` file of NLTE data (LAMDA, EMAA; ``meta["kind"] == "nlte"``), in the
#: order they are written. ``partners`` is a comma-separated list of the collision partners.
NLTE_KV_KEYS = (
    "database",
    "dataset",
    "molecule",
    "isotopologue",
    "spin_isomer",
    "mass",
    "n_levels",
    "n_lines",
    "e_max",
    "n_partners",
    "partners",
)


def write_kv(path: str | os.PathLike, meta: dict) -> None:
    """Write the Fortran-friendly ``key = value`` file.

    The file starts with two ``#`` comment lines, followed by one line per key of
    :data:`KV_KEYS` (line lists) or :data:`NLTE_KV_KEYS` (NLTE data,
    ``meta["kind"] == "nlte"``). ``pf_tmin`` and ``pf_tmax`` are taken from
    ``meta["partition_function"]``; booleans are written as ``T``/``F`` and unknown
    values as ``-1``. The file is ASCII; other characters are replaced by ``?``.

    Parameters
    ----------
    path : str or os.PathLike
        Output ``.kv`` file.
    meta : dict
        Metadata of the isotopologue (the content of the ``.json`` file).
    """
    lines = [
        "# astrolinedata metadata for Fortran readers (key = value; -1 = unknown)",
        "# full metadata: the .json file with the same name",
    ]
    if meta.get("kind") == "nlte":
        partners = meta.get("collision_partners", [])
        values = {key: meta.get(key) for key in NLTE_KV_KEYS}
        values["n_partners"] = len(partners)
        values["partners"] = ",".join(p["name"] for p in partners) or None
        lines += [f"{key} = {_kv_value(values[key])}" for key in NLTE_KV_KEYS]
        Path(path).write_text("\n".join(lines) + "\n", encoding="ascii", errors="replace")
        return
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
        "wl_min": meta.get("wl_min"),
        "wl_max": meta.get("wl_max"),
        "pf_tmin": pf.get("tmin"),
        "pf_tmax": pf.get("tmax"),
    }
    lines += [f"{key} = {_kv_value(values[key])}" for key in KV_KEYS]
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii", errors="replace")


def read_kv(path: str | os.PathLike) -> dict[str, str]:
    """Read a ``.kv`` file.

    Empty lines, ``#`` comment lines and lines without ``=`` are skipped.

    Parameters
    ----------
    path : str or os.PathLike
        The ``.kv`` file.

    Returns
    -------
    dict of str to str
        The values as strings (not converted), keyed by name.
    """
    out: dict[str, str] = {}
    for line in Path(path).read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        out[key.strip()] = value.strip()
    return out
