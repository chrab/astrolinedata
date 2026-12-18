"""ExoMol backend.

ExoMol data is downloaded and converted with PyExoCross, the ExoMol conversion
tool, and its output is used as is (intensities without abundance scaling,
broadening defaults and quantum-number fields as PyExoCross writes them). The
partition function is the dataset's own ``.pf`` file, as ExoMol recommends (Tennyson
et al. 2024, §2.8); PyExoCross computes the intensities with it too. This module only
calls PyExoCross, moves/renames the output, puts Q(T) from the ``.pf`` file on the
configured temperature grid and writes the metadata. The only PyExoCross options it chooses are the quantum
numbers written into the four .par quanta fields (see :func:`select_quanta`).

This module contains :class:`ExomolBackend`, the parsers of the ExoMol master file and
API (:func:`parse_exomol_all`, :func:`parse_exomol_api`), :class:`DatasetInfo`, and the
quantum-number selection (:func:`select_quanta`, :class:`QuantaSelection`).

Data flow:

* Catalogue: the ExoMol master file https://www.exomol.com/db/exomol.all
  (lists the recommended dataset of each isotopologue; cached 7 days as
  ``<cache>/exomol/exomol.all``).
* Datasets: the ExoMol API https://exomol.com/api/?molecule=<M>&datatype=linelist
  lists all line-list datasets of a molecule with a ``recommended`` flag (the same
  API PyExoCross uses to pick the recommended dataset; cached 7 days as
  ``<cache>/exomol/api/<M>.json``). Used for isotopologues that are not in exomol.all
  and to check explicit dataset names.
* Download: PyExoCross downloads the dataset files (``.def.json``, ``.states.bz2``,
  ``.trans.bz2``, ...; with ``wget``) into the raw cache
  ``<cache>/exomol/<molecule>/<iso_slug>/<dataset>/`` (same layout as exomol.com).
* Conversion: PyExoCross converts the line list to the HITRAN ``.par`` format in a
  temporary directory ``<cache>/exomol/_work/<iso_slug>__<dataset>/``. The ``.par`` is
  moved to the output directory, the dataset's ``.pf`` is interpolated onto the
  configured grid and written with the line-count header, and the ``.def.json`` is
  copied next to them. PyExoCross output goes to log files in ``<cache>/exomol/logs/``
  (unless verbose).
* Updates: the dataset version in the remote ``.def.json`` compared with the
  local one, plus changes of the recommended dataset in exomol.all.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import warnings
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

import numpy as np

from ..formats.par import check_par
from ..formats.pf import read_pf, write_pf
from ..log import captured_output, logger, status_line
from ..metadata import base_metadata, now_iso
from ..net import DownloadError, cached_text, content_length, get_json, get_text
from ..references import dataset_reference, reference
from ..species import Isotopologue, molecule_dirname, molecule_matches
from .base import (
    Backend,
    DatasetChoiceError,
    NotFoundError,
    NuRange,
    TooLargeError,
    UpdateInfo,
    describe_selection,
    nu_range_metadata,
    nu_range_suffix,
    selection_suffix,
    tabulated_pf_on_grid,
)
from .nlte import is_main_slug

#: ExoMol master file: all molecules and isotopologues with their recommended dataset.
MASTER_URL = "https://www.exomol.com/db/exomol.all"
#: Base URL of the ExoMol data files (``<DB_URL>/<molecule>/<iso_slug>/<dataset>/``).
DB_URL = "https://www.exomol.com/db"


def dataset_url(molecule: str, iso_slug: str, dataset: str) -> str:
    """URL of the directory of an ExoMol dataset, ending with ``/``.

    ExoMol writes a charge in its paths as ``_p``/``_m`` (``CH+`` -> ``CH_p``), as
    :func:`~astrolinedata.species.molecule_dirname` does, while exomol.all names the
    molecule ``CH+``.

    Parameters
    ----------
    molecule : str
        Molecule formula as in exomol.all (``CH+``) or as a directory name (``CH_p``).
    iso_slug : str
        Iso slug, e.g. ``12C-1H_p``.
    dataset : str
        Dataset name, e.g. ``PYT``.

    Returns
    -------
    str
        ``<DB_URL>/<molecule dir>/<iso_slug>/<dataset>/``.
    """
    return f"{DB_URL}/{molecule_dirname(molecule)}/{iso_slug}/{dataset}/"
#: Bytes per line of a ``.par`` file (160 characters + newline), for size estimates.
PAR_BYTES_PER_LINE = 161
#: ExoMol API that lists all line-list datasets of a molecule.
API_URL = "https://exomol.com/api/?molecule={molecule}&datatype=linelist"
#: Maximum age [days] of the cached master file and API answers before they are fetched
#: again.
CATALOGUE_MAX_AGE_DAYS = 7.0
#: Dummy HITRAN molecule/isotopologue id passed to PyExoCross (``species_id``) and
#: written into the M and I fields of the .par lines (M=99, I=1).
SPECIES_ID = 991


@dataclass(frozen=True)
class DatasetInfo:
    """One line-list dataset of an isotopologue, as listed by the ExoMol API.

    Attributes
    ----------
    name : str
        Dataset name, e.g. ``"EBJT"``.
    description : str
        Description from the API (whitespace collapsed); empty if none.
    recommended : bool
        True if the API marks the dataset as recommended.
    has_states : bool
        True if the dataset has a states file ``<iso_slug>__<dataset>.states.bz2``,
        which PyExoCross needs for the conversion.
    files : tuple of str
        File URLs of the dataset (``https://www.exomol.com/db/...``), as listed by the
        API.
    """

    name: str
    description: str = ""
    recommended: bool = False
    has_states: bool = True  # PyExoCross needs <iso>__<dataset>.states.bz2
    files: tuple[str, ...] = ()

    def segments(self) -> list[tuple[float, float, str]]:
        """Wavenumber segments of the transition files, sorted by wavenumber.

        Returns
        -------
        list of tuple
            ``(lo, hi, url)`` [cm-1] per file ``<name>__<lo>-<hi>.trans.bz2``; empty if
            the transitions are in one file ``<name>.trans.bz2``.
        """
        out = []
        for url in self.files:
            m = _SEGMENT_RE.search(url)
            if m and url.split("/")[-2] == self.name:
                out.append((float(m.group(1)), float(m.group(2)), url))
        return sorted(out)


#: Wavenumber segment in a transition-file name: ``__<lo>-<hi>.trans.bz2``.
_SEGMENT_RE = re.compile(r"__(\d+)-(\d+)\.trans\.bz2$")


def parse_exomol_api(data: dict) -> dict[str, list[DatasetInfo]]:
    """Datasets per iso slug from an ExoMol API answer (``datatype=linelist``).

    The API keys isotopologues by formula ("(28Si)(16O)"); the iso slug is taken
    from the file URLs (``exomol.com/db/<molecule>/<slug>/<dataset>/<file>``).

    Parameters
    ----------
    data : dict
        Decoded JSON answer of :data:`API_URL`.

    Returns
    -------
    dict of str to list of DatasetInfo
        Datasets per iso slug, in the order of the answer. Datasets without a file
        URL that gives the slug are left out.
    """
    out: dict[str, list[DatasetInfo]] = {}
    for iso_info in data.values():
        if not isinstance(iso_info, dict):
            continue
        for name, info in (iso_info.get("linelist") or {}).items():
            if not isinstance(info, dict):
                continue  # e.g. "data type": "line list"
            slug, has_states, urls = None, False, []
            for f in info.get("files", []):
                url = str(f.get("url", ""))
                urls.append(url if url.startswith("http") else f"https://www.{url}")
                parts = url.split("/")
                if len(parts) >= 6 and parts[-2] == name:
                    slug = parts[-3]
                    has_states = has_states or parts[-1] == f"{slug}__{name}.states.bz2"
            if slug is None:
                continue
            out.setdefault(slug, []).append(
                DatasetInfo(
                    name=name,
                    description=" ".join(str(info.get("description", "")).split()),
                    recommended=info.get("recommended") is True,
                    has_states=has_states,
                    files=tuple(urls),
                )
            )
    return out


def format_dataset_options(options: list[DatasetInfo]) -> str:
    """Format datasets as an indented list for messages, one dataset per line.

    Each line holds the name and the description, marked ``(recommended)`` or with a
    note if there is no states file (PyExoCross cannot convert the dataset).

    Parameters
    ----------
    options : list of DatasetInfo
        Datasets to list.

    Returns
    -------
    str
        The lines joined with newlines (no trailing newline).
    """
    width = max((len(d.name) for d in options), default=0)
    rows = []
    for d in options:
        note = "" if d.has_states else " [no states file: PyExoCross cannot convert it]"
        rec = " (recommended)" if d.recommended else ""
        rows.append(f"  {d.name:{width}s}  {d.description}{rec}{note}")
    return "\n".join(rows)


def parse_exomol_all(text: str) -> tuple[str | None, list[Isotopologue]]:
    """Parse the ExoMol master file. Returns (master version, isotopologues).

    Parameters
    ----------
    text : str
        Content of ``exomol.all`` (one value per line, followed by a ``#`` comment that
        names it).

    Returns
    -------
    master_version : str or None
        Version of the master file (value of its second line).
    isotopologues : list of Isotopologue
        One :class:`~astrolinedata.species.Isotopologue` per isotopologue entry, with
        ``database="exomol"``, ``molecule`` (the molecule formula), ``iso_slug``, the
        recommended ``dataset``, its ``version`` and the isotopologue ``formula``.
        ``extra`` holds ``"names"`` (molecule names), ``"inchikey"`` and
        ``"recommended": True``.

    Raises
    ------
    ValueError
        If the file does not have the expected structure.
    """
    rows = []
    for line in text.splitlines():
        value, _, comment = line.partition("#")
        rows.append((value.strip(), comment.strip().lower()))
    master_version = rows[1][0] if len(rows) > 1 else None

    out: list[Isotopologue] = []
    i = 0
    while i < len(rows):
        value, comment = rows[i]
        if not comment.startswith("number of molecule names"):
            i += 1
            continue
        n_names = int(value)
        names = [rows[i + 1 + k][0] for k in range(n_names)]
        i += 1 + n_names
        formula, comment = rows[i]
        if "formula" not in comment:
            raise ValueError(f"exomol.all line {i + 1}: expected the molecule formula, got {comment!r}")
        n_iso = int(rows[i + 1][0])
        i += 2
        for _ in range(n_iso):
            inchikey, slug, iso_formula, dataset, version = (rows[i + k][0] for k in range(5))
            if "slug" not in rows[i + 1][1]:
                raise ValueError(f"exomol.all line {i + 2}: expected an iso-slug, got {rows[i + 1][1]!r}")
            out.append(
                Isotopologue(
                    database="exomol",
                    molecule=formula,
                    iso_slug=slug,
                    dataset=dataset,
                    formula=iso_formula,
                    version=version,
                    extra={"names": names, "inchikey": inchikey, "recommended": True},
                )
            )
            i += 5
    return master_version, out


#: Width (characters) of each of the four .par quanta fields (V', V'', Q', Q'').
QUANTA_WIDTH = 15
# optional states-file fields between J and the quantum numbers (lower case)
_OPTIONAL_STATE_FIELDS = {"unc", "uncertainty", "tau", "lifetime", "gfactor", "gfac", "lande"}
_ELECTRONIC_LABELS = {"elecstate", "electronicstate", "elstate", "state", "estate"}
_VIBRATIONAL = re.compile(r"(v\d*|l\d*|gvib)", re.IGNORECASE)
# preferred order of the rotational labels after J (lower case); others follow in file order
_LOCAL_ORDER = ("k", "ka", "kc", "n", "omega", "taui", "gtot", "grot", "gamma_rot", "+/-", "e/f", "f")
# Hund's case (a) projections that are half-integers for an odd number of electrons, but
# declared as integers in some .def.json files (MgH/XAB: I5 for Omega = 0.5)
_HALF_INTEGER_LABELS = {"omega", "sigma"}


@dataclass(frozen=True)
class QuantaSelection:
    """Quantum-number labels PyExoCross writes into the .par quanta fields.

    ``global_`` goes into V' and V'' (vibronic), ``local`` into Q' and Q'' (rotational).
    Each field is the concatenation of the formatted values (``widths``), right-justified
    in 15 characters. ``dropped`` lists the labels that did not fit.

    Created by :func:`select_quanta`.

    Attributes
    ----------
    global_ : tuple of str
        Labels written into the global quanta fields V' and V'', in order.
    local : tuple of str
        Labels written into the local quanta fields Q' and Q'', in order (``"J"``
        first, if present).
    formats : dict of str to str
        C format (e.g. ``"%3d"``, ``"%7.1f"``) per label, as passed to PyExoCross. Holds
        formats of all labels written and may contain more (e.g. the dropped ones).
    dropped : tuple of str
        Labels that did not fit into the 15 characters and are not written.
    """

    global_: tuple[str, ...]
    local: tuple[str, ...]
    formats: dict  # label -> C format passed to PyExoCross
    dropped: tuple[str, ...]

    def width(self, label: str) -> int:
        """Field width of one label, from its format.

        Parameters
        ----------
        label : str
            A key of :attr:`formats`.

        Returns
        -------
        int
            The width of the C format (``"%7.1f"`` -> 7).

        Raises
        ------
        KeyError
            If ``label`` is not in :attr:`formats`.
        ValueError
            If the format has no width.
        """
        return _format_width(self.formats[label])

    def pyexocross_options(self) -> dict:
        """Keyword arguments for ``pyexocross.conversion()``.

        Returns
        -------
        dict
            ``global_qn_label_list`` and ``global_qn_format_list`` if :attr:`global_` is
            not empty, ``local_qn_label_list`` and ``local_qn_format_list`` if
            :attr:`local` is not empty (lists of labels and of their C formats).
        """
        options = {}
        if self.global_:
            options["global_qn_label_list"] = list(self.global_)
            options["global_qn_format_list"] = [self.formats[q] for q in self.global_]
        if self.local:
            options["local_qn_label_list"] = list(self.local)
            options["local_qn_format_list"] = [self.formats[q] for q in self.local]
        return options

    def as_metadata(self) -> dict:
        """Layout of the quanta fields for the metadata (``line_list.quanta``).

        Returns
        -------
        dict
            ``"global"`` and ``"local"``: lists of ``{"label", "format", "width"}``
            dicts in field order; ``"not_written"``: the dropped labels; ``"layout"``: a
            short description of how the values are combined. With this, the fields
            can be split into the single quantum numbers again.
        """

        def entry(q):
            return {"label": q, "format": self.formats[q], "width": self.width(q)}

        return {
            "global": [entry(q) for q in self.global_],
            "local": [entry(q) for q in self.local],
            "not_written": list(self.dropped),
            "layout": "values concatenated in this order, right-justified in 15 characters",
        }


def _format_width(fmt: str) -> int:
    """Width of a C format (``"%-7.1f"`` -> 7); ValueError if it has none."""
    m = re.match(r"%-?(\d+)", fmt)
    if m is None:
        raise ValueError(f"quantum-number format without width: {fmt!r}")
    return int(m.group(1))


def _c_format(field: dict) -> str | None:
    """C format of a states-file field: ``cfmt``, else derived from ``ffmt`` (I3 -> %3d)."""
    if field.get("cfmt"):
        return str(field["cfmt"])
    parts = []
    for part in str(field.get("ffmt", "")).split("/"):
        m = re.fullmatch(r"\s*(I|F|A|ES|E)(\d+)(?:\.(\d+))?\s*", part)
        if m is None:
            return None
        kind, width, decimals = m.groups()
        conv = {"I": "d", "A": "s", "F": "f", "ES": "e", "E": "e"}[kind]
        parts.append(f"%{width}.{decimals}{conv}" if decimals else f"%{width}{conv}")
    return "/".join(parts) or None


def select_quanta(definition: dict) -> QuantaSelection:
    """Choose the ExoMol quantum numbers for the .par quanta fields (15 characters each).

    The ExoMol states file starts with ID, E, g and J, then the optional uncertainty,
    lifetime and g-factor, then the quantum numbers, then ``Auxiliary:`` fields. The
    quantum numbers are named without their prefix (``dcs:v`` -> ``v``), as PyExoCross
    names them.

    * global (V', V''): electronic state, then vibrational labels (v, v1, ..., l, Gvib)
    * local (Q', Q''): J, then K/Ka/Kc/N/Omega/symmetry/parity labels, then the rest

    Labels are taken in that order while they fit into 15 characters. Formats are those
    of the .def.json, with two changes: Omega and Sigma get one decimal when declared as
    integers (they are half-integers for an odd number of electrons), and a combined
    format such as ``%7d/%7.1f`` (J, integer or half-integer) becomes the float one,
    which PyExoCross can use and which loses nothing.

    Parameters
    ----------
    definition : dict
        Content of the dataset's ``.def.json`` file. Uses
        ``dataset.states.states_file_fields`` (names and ``cfmt``/``ffmt`` formats)
        and ``dataset.states.num_quanta``.

    Returns
    -------
    QuantaSelection
        The labels for the global and local fields, their formats and the labels that
        did not fit.

    Raises
    ------
    ValueError
        If a selected format has no width.

    Notes
    -----
    * Fields are identified by position, not by name (``gtot`` is the degeneracy in
      some files, ``Gtot`` a symmetry label in others).
    * Fields without a usable format (no ``cfmt``, ``ffmt`` not of the I/F/A/E/ES
      type) are skipped. If ``num_quanta`` is given, only the first ``num_quanta``
      of the remaining quantum numbers after J are used.
    * Global labels are the electronic-state labels (``state``, ``ElecState``, ...),
      then labels of the form ``v``, ``v1``, ``l``, ``l2``, ``Gvib``, each group in file
      order (case-insensitive). The local order after J is ``K``, ``Ka``, ``Kc``,
      ``N``, ``Omega``, ``taui``, ``gtot``, ``Grot``, ``Gamma_rot``, ``+/-``, ``e/f``,
      ``f`` (case-insensitive); other labels follow in file order.

    Examples
    --------
    Results for two ExoMol datasets (values left-padded in 15 characters):

    * MgH/XAB: global ``X2SIGMA+  8`` (state, v), local ``20.5  0.5-f`` (J, Omega,
      parity, e/f); Lambda and Sigma do not fit.
    * SiO/EBJT: global ``23`` (v), local ``1.0`` (J).
    """
    fields = definition.get("dataset", {}).get("states", {}).get("states_file_fields", [])
    num_quanta = definition.get("dataset", {}).get("states", {}).get("num_quanta")
    formats: dict[str, str] = {}
    quanta: list[str] = []
    rest = list(fields[4:])  # after ID, E, g, J
    while rest and str(rest[0].get("name", "")).split(":")[-1].lower() in _OPTIONAL_STATE_FIELDS:
        rest.pop(0)
    for f in fields[3:4] + rest:
        name = str(f.get("name", ""))
        if name.lower().startswith("auxiliary"):
            continue
        label = name.split(":")[-1]
        fmt = _c_format(f)
        if fmt is None:
            continue
        if "/" in fmt:  # "integer or half-integer" (J: %7d/%7.1f); PyExoCross needs one format
            alternatives = fmt.split("/")
            fmt = next((a for a in alternatives if a.endswith("f")), alternatives[0])
        m = re.fullmatch(r"%(\d+)d", fmt)
        if m and label.lower() in _HALF_INTEGER_LABELS:
            fmt = f"%{m.group(1)}.1f"
        if f is fields[3]:
            formats["J"] = fmt
        else:
            quanta.append(label)
            formats[label] = fmt
    if num_quanta is not None:
        quanta = quanta[: int(num_quanta)]

    electronic = [q for q in quanta if q.lower() in _ELECTRONIC_LABELS]
    vibrational = [q for q in quanta if _VIBRATIONAL.fullmatch(q)]
    global_candidates = electronic + vibrational
    others = [q for q in quanta if q not in global_candidates]
    order = {name: i for i, name in enumerate(_LOCAL_ORDER)}
    others.sort(key=lambda q: order.get(q.lower(), len(order)))  # stable: file order for the rest
    local_candidates = (["J"] if "J" in formats else []) + others

    def fill(candidates):
        chosen, used, dropped = [], 0, []
        for q in candidates:
            width = _format_width(formats[q])
            if used + width <= QUANTA_WIDTH:
                chosen.append(q)
                used += width
            else:
                dropped.append(q)
        return chosen, dropped

    global_, dropped_g = fill(global_candidates)
    local, dropped_l = fill(local_candidates)
    return QuantaSelection(tuple(global_), tuple(local), formats, tuple(dropped_g + dropped_l))


def _pyexocross():
    """Import and return the ``pyexocross`` module.

    Raises ImportError with an install hint if PyExoCross is missing, or with the
    underlying error if PyExoCross is installed but its import fails (e.g. a
    dependency PyExoCross does not declare, such as ``bs4``).
    """
    # Import with the real sys.stdout: PyExoCross stores the stream it sees at import
    # time (pyexocross.base.log._ORIGINAL_STDOUT) and uses it for every later call.
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            import pyexocross
    except ImportError as exc:
        if isinstance(exc, ModuleNotFoundError) and exc.name == "pyexocross":
            msg = "ExoMol support needs PyExoCross: pip install 'astrolinedata[exomol]'"
        else:
            msg = f"PyExoCross is installed but cannot be imported: {exc}"
        raise ImportError(msg) from exc
    return pyexocross


#: Warning when the number of states without energy is not known (see :func:`_missing_states_note`).
MISSING_STATES_NOTE = (
    "some transitions refer to states without energy (nan in the states file); "
    "PyExoCross leaves these transitions out"
)


@contextmanager
def _consistent_parquet_chunks(casts: list[tuple[str, str, str]]) -> Iterator[None]:
    """Make the chunks of a Parquet file written by PyExoCross use one schema.

    Workaround for PyExoCross 1.1.22: its range cache (``writerangecache``) writes the
    transitions chunk by chunk, and the column types of a chunk come from its data:

    - A transition to a state that PyExoCross dropped (energy ``nan`` in the states
      file) makes the integer columns (``g'``, ``g"``) float64 in that chunk.
    - A text column without any value in a chunk (e.g. ``tau'`` where the states
      file has no lifetimes) gets the type ``null``.

    ``pyarrow`` then refuses the next chunk ("Table schema does not match schema used
    to create file"). Inside this context, ``pyarrow.parquet.ParquetWriter`` casts every
    table to the schema of the file before it writes it. PyExoCross has already removed
    the rows with missing states, so the cast does not change any value; a cast that
    would change one fails.

    Parameters
    ----------
    casts : list of (str, str, str)
        Receives ``(column, type in the chunk, type in the file)`` for every column
        that was cast, once per column and type pair (empty if nothing was cast).
    """
    try:
        import pyarrow.parquet as pq
    except ImportError:
        yield
        return
    original = pq.ParquetWriter

    class _CastingParquetWriter(original):
        def write_table(self, table, row_group_size=None):
            if not table.schema.equals(self.schema, check_metadata=False):
                for field in table.schema:
                    index = self.schema.get_field_index(field.name)
                    if index >= 0 and self.schema.field(index).type != field.type:
                        cast = (field.name, str(field.type), str(self.schema.field(index).type))
                        if cast not in casts:
                            casts.append(cast)
                table = table.cast(self.schema)
            super().write_table(table, row_group_size=row_group_size)

    pq.ParquetWriter = _CastingParquetWriter
    try:
        yield
    finally:
        pq.ParquetWriter = original


def _missing_state_casts(casts: list[tuple[str, str, str]]) -> list[str]:
    """Columns of :func:`_consistent_parquet_chunks` casts that point to missing states.

    A cast from the type ``null`` (no value in a chunk) is harmless. Any other cast
    (e.g. ``g'`` float64 instead of int32) comes from transitions to states that
    PyExoCross dropped.

    Parameters
    ----------
    casts : list of (str, str, str)
        ``(column, type in the chunk, type in the file)``.

    Returns
    -------
    list of str
        The column names, each once, in the order of ``casts``.
    """
    return list(dict.fromkeys(name for name, chunk_type, _ in casts if chunk_type != "null"))


def _states_without_energy(raw: Path, definition: dict) -> int | None:
    """Number of states that PyExoCross dropped because their energy is ``nan``.

    PyExoCross keeps only the states with an energy and stores them in its cache
    (``.pyexocross_cache/manifest.json`` names the file). The difference to
    ``number_of_states`` in the ``.def.json`` is the number of dropped states. Only the
    Parquet metadata is read.

    Parameters
    ----------
    raw : Path
        Directory of the downloaded dataset (with ``.pyexocross_cache``).
    definition : dict
        The dataset's ``.def.json``.

    Returns
    -------
    int or None
        Number of dropped states (0 if none), or None if it cannot be determined (no
        PyExoCross states cache, no ``number_of_states``, or pyarrow missing).
    """
    try:
        import pyarrow.parquet as pq

        total = int(definition["dataset"]["states"]["number_of_states"])
        cache = raw / ".pyexocross_cache"
        manifest = json.loads((cache / "manifest.json").read_text())
        kept = pq.ParquetFile(cache / manifest["states"]["path"]).metadata.num_rows
    except (ImportError, OSError, KeyError, TypeError, ValueError):
        return None
    return max(total - kept, 0)


def _missing_states_note(raw: Path, definition: dict, casts: list[tuple[str, str, str]]) -> str | None:
    """Warning text if transitions of the dataset refer to states without energy.

    Parameters
    ----------
    raw : Path
        Directory of the downloaded dataset.
    definition : dict
        The dataset's ``.def.json``.
    casts : list of (str, str, str)
        Casts made by :func:`_consistent_parquet_chunks` during the conversion.

    Returns
    -------
    str or None
        The text, with the number of dropped states if known; None if no state is
        missing.
    """
    dropped = _states_without_energy(raw, definition)
    if dropped:
        total = definition["dataset"]["states"]["number_of_states"]
        return (f"{dropped} of {total} states have no energy (nan in the states file); "
                "PyExoCross leaves the transitions to these states out")
    if dropped is None and _missing_state_casts(casts):
        return MISSING_STATES_NOTE
    return None


class PyExoCrossStatus:
    """Status text for :func:`~astrolinedata.log.status_line` from the output of PyExoCross.

    Call it with each line of the PyExoCross log; it returns a short status text, or
    None if the line changes nothing. The steps of ``pyexocross.conversion``: reading
    the states, building the Parquet caches (first conversion of a dataset only),
    reading the transitions (``Processing <file> [###   ]  30%``), combining the
    results (``Combining <file> ...``) and writing the ``.par`` file. With several
    transition files, the status counts the finished files.

    The texts come from PyExoCross 1.1.22; with other texts the status stays empty and
    the status line shows only the elapsed time.
    """

    _PROGRESS = re.compile(r"^\s*(?P<what>Processing|Combining) (?P<file>\S+) \[[^\]]*\]\s+(?P<pct>\d+)%\s*$")
    _NFILES = re.compile(r"^Number of selected transitions files\s*:\s*(\d+)")
    _STEPS = (
        ("Reading states", "reading states"),
        ("Creating states Parquet cache", "building the states cache"),
        ("Creating range Parquet cache", "building the transition cache"),
        ("Adding QN columns to range Parquet cache", "building the transition cache"),
        ("Saving HITRAN format data", "writing the .par file"),
    )

    def __init__(self) -> None:
        """Start without known files."""
        self.n_files = 0
        self.done: set[str] = set()

    def __call__(self, line: str) -> str | None:
        """Status after ``line``, or None if the line does not change it.

        Parameters
        ----------
        line : str
            One line of PyExoCross output.

        Returns
        -------
        str or None
            E.g. ``"reading states"``, ``"transitions: reading 40%"`` or
            ``"transitions: 3 of 12 files done"``.
        """
        if m := self._NFILES.match(line):
            self.n_files = int(m[1])
            return None
        if m := self._PROGRESS.match(line):
            pct = int(m["pct"])
            if m["what"] == "Combining" and pct >= 100:
                self.done.add(m["file"])
            if self.n_files > 1:
                return f"transitions: {len(self.done)} of {self.n_files} files done"
            return f"transitions: {'reading' if m['what'] == 'Processing' else 'combining'} {pct}%"
        for prefix, status in self._STEPS:
            if line.startswith(prefix):
                return status
        return None


def _check_pyexocross_par(par: Path, name: str, log: Path | None) -> None:
    """Stop if PyExoCross wrote a faulty ``.par`` file.

    Every line must have 160 characters and no ``nan``/``inf`` in a numeric field
    (:func:`~astrolinedata.formats.par.check_par`). PyExoCross 1.1.22 can write such
    files, e.g. ``Ierr`` as ``300000.0`` (162 characters) and ``g'``/``g"`` of the wrong
    transition when the line list has transitions with E' < E". An empty file is not
    checked here (see :meth:`ExomolBackend.convert`).

    Parameters
    ----------
    par : Path
        The ``.par`` file written by PyExoCross (in the work directory).
    name : str
        Name of the dataset, e.g. ``"27Al-16O__ATP"``.
    log : Path or None
        The PyExoCross log file (None in verbose mode).

    Raises
    ------
    RuntimeError
        If the file has faulty lines; the message lists them. The file is kept.
    """
    check = check_par(par)
    if check.n_lines == 0 or check.ok:
        return
    where = f"file kept: {par}" + (f"; log: {log}" if log else "")
    raise RuntimeError(f"PyExoCross wrote a faulty .par file for {name}: {check.describe()} ({where})")


def _pyexocross_version() -> str | None:
    """Installed PyExoCross version, or None."""
    try:
        return pkg_version("pyexocross")
    except PackageNotFoundError:
        return None


def read_exomol_pf(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read an ExoMol ``.pf`` file: ``T Q(T) [W(T)]`` per line, no header.

    Format of Tennyson et al. 2016, Table 23 (T in 1 K steps as a rule; a third
    column, the cooling function, is ignored).

    Parameters
    ----------
    path : pathlib.Path
        The ``<iso_slug>__<dataset>.pf`` file of the raw cache.

    Returns
    -------
    T, Q : numpy.ndarray
        Temperatures [K] (increasing) and partition function.

    Raises
    ------
    ValueError
        If the file cannot be read, has fewer than two rows or T does not increase.
    """
    try:
        data = np.loadtxt(path, usecols=(0, 1), ndmin=2)
    except ValueError as exc:
        raise ValueError(f"cannot read the ExoMol partition function {path}: {exc}") from exc
    if data.shape[0] < 2 or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"{path}: needs at least two rows with increasing T")
    return data[:, 0], data[:, 1]


def trans_files(raw: Path, name: str) -> list[Path]:
    """Transition files of the current version of dataset ``name`` in ``raw``.

    These are ``<name>.trans.bz2`` or the wavenumber segments
    ``<name>__<lo>-<hi>.trans.bz2``; older versions (``<name>_v2.trans.bz2``,
    ``<name>__<yyyymmdd>.trans.bz2``) are not included, as in PyExoCross.

    Parameters
    ----------
    raw : pathlib.Path
        Raw cache directory of the dataset.
    name : str
        ``<iso_slug>__<dataset>``.

    Returns
    -------
    list of pathlib.Path
        The files, sorted by name.
    """
    segment = re.compile(rf"{re.escape(name)}__\d+-\d+\.trans\.bz2")
    return sorted(
        f for f in raw.glob(f"{name}*.trans.bz2") if f.name == f"{name}.trans.bz2" or segment.fullmatch(f.name)
    )


class ExomolBackend(Backend):
    """Backend for the ExoMol database, using PyExoCross for download and conversion.

    Isotopologues are identified by molecule formula (or molecule name, e.g.
    ``"water"``), iso slug (``"28Si-16O"``) and dataset (``"EBJT"``). See the module
    description for the data flow. Download and conversion need PyExoCross
    (``pip install "astrolinedata[exomol]"``) and ``wget``.

    Parameters
    ----------
    config : Config
        Configuration (:class:`~astrolinedata.config.Config`); this backend uses the
        directories, the partition-function grid (``pf_tmin``, ``pf_tmax``, ``pf_tstep``), the
        output format and ``verbose``.

    Attributes
    ----------
    name : str
        ``"exomol"``.
    config : Config
        The configuration passed to the constructor.
    master_version : str or None
        Version of the exomol.all file, set when :meth:`catalogue` reads it.

    Examples
    --------
    >>> from astrolinedata.config import load_config
    >>> backend = ExomolBackend(load_config())  # doctest: +SKIP
    >>> iso = backend.find("SiO", "28Si-16O", dataset="EBJT")  # doctest: +SKIP
    >>> backend.fetch(iso)  # doctest: +SKIP
    """

    name = "exomol"

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None
        self.master_version: str | None = None

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """Isotopologues with a recommended dataset, from the ExoMol master file.

        exomol.all is read from the cache if it is younger than
        :data:`CATALOGUE_MAX_AGE_DAYS` and fetched otherwise; the parsed list is kept in
        memory and :attr:`master_version` is set. Isotopologues without a recommended
        dataset are not in this list (see :meth:`list_species` and :meth:`datasets`).

        Parameters
        ----------
        refresh : bool, optional
            Fetch exomol.all again and parse it, even if it is cached.

        Returns
        -------
        list of Isotopologue
            See :func:`parse_exomol_all`.

        Raises
        ------
        astrolinedata.net.DownloadError
            If the file cannot be fetched and is not cached, or lists no isotopologues.
        ValueError
            If the file does not have the expected structure.
        """
        if self._catalogue is None or refresh:
            text = cached_text(MASTER_URL, self.cache_dir / "exomol.all", CATALOGUE_MAX_AGE_DAYS, refresh)
            self.master_version, entries = parse_exomol_all(text)
            if not entries:
                raise DownloadError(f"no isotopologues found in {MASTER_URL}")
            self._catalogue = entries
        return self._catalogue

    def _master_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Entries of exomol.all (only isotopologues with a recommended dataset).

        Like :meth:`Backend.list_species`, but a molecule name (``"water"``) is also accepted.
        """
        hits = super().list_species(molecule, refresh)
        if molecule is not None and not hits:  # also accept molecule names ("water")
            q = molecule.strip().casefold()
            hits = [e for e in self.catalogue(refresh) if any(q == n.casefold() for n in e.extra.get("names", []))]
        return hits

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Isotopologues from exomol.all, for one molecule also those only in the API.

        For one molecule, the isotopologues without a recommended dataset in
        exomol.all are added from the ExoMol API (one entry per dataset).
        Recommended entries get ``extra["other_datasets"]``; API-only entries have
        ``extra["recommended"]`` as given by the API (normally False). Without network
        only exomol.all is used.

        Parameters
        ----------
        molecule : str or None, optional
            Molecule formula or name (e.g. ``"H2O"`` or ``"water"``). None lists all
            entries of exomol.all (no API call).
        refresh : bool, optional
            Fetch exomol.all and the API answer again, even if they are cached.

        Returns
        -------
        list of Isotopologue
            For one molecule: the exomol.all entries, each with
            ``extra["other_datasets"]`` (names of the other datasets of that
            isotopologue), followed by one entry per dataset of the isotopologues that
            are only known to the API (with ``extra["recommended"]`` from the API and
            ``extra["description"]``). If the API cannot be reached, only the
            exomol.all entries (with a warning). Empty if the molecule is unknown.
        """
        hits = self._master_species(molecule, refresh)
        if molecule is None or not hits:
            return hits
        try:
            by_iso = self.datasets(hits[0].molecule, refresh=refresh)
        except DownloadError as exc:
            logger.warning("ExoMol API not available, listing only recommended datasets: %s", exc)
            return hits
        out: list[Isotopologue] = []
        listed = {e.iso_slug for e in hits}
        master_sets = {(e.iso_slug, e.dataset) for e in hits}
        for e in hits:
            others = [d.name for d in by_iso.get(e.iso_slug, []) if (e.iso_slug, d.name) not in master_sets]
            out.append(replace(e, extra={**e.extra, "other_datasets": others}))
        template = hits[0]
        for slug, options in by_iso.items():
            if slug in listed:
                continue
            for d in options:
                out.append(
                    Isotopologue(
                        database=self.name,
                        molecule=template.molecule,
                        iso_slug=slug,
                        dataset=d.name,
                        extra={"names": template.extra.get("names", []), "recommended": d.recommended,
                               "description": d.description},
                    )
                )
        return out

    def _entries(self, molecule) -> list[Isotopologue]:
        """exomol.all entries of a molecule; :class:`NotFoundError` if there are none."""
        entries = self._master_species(str(molecule))
        if not entries:
            raise NotFoundError(f"molecule {molecule!r} not found in ExoMol (see `astrolinedata list exomol`)")
        return entries

    def datasets(self, molecule: str, refresh: bool = False) -> dict[str, list[DatasetInfo]]:
        """All line-list datasets of a molecule per iso slug (ExoMol API, cached).

        The API answer is cached as ``<cache_dir>/api/<molecule>.json`` for
        :data:`CATALOGUE_MAX_AGE_DAYS`; if it cannot be fetched, a stale cached copy is
        used.

        Parameters
        ----------
        molecule : str
            Molecule formula or name; it must be in exomol.all.
        refresh : bool, optional
            Fetch the API answer again, even if it is cached.

        Returns
        -------
        dict of str to list of DatasetInfo
            See :func:`parse_exomol_api`.

        Raises
        ------
        NotFoundError
            If the molecule is not in exomol.all.
        astrolinedata.net.DownloadError
            If the API cannot be reached (and nothing is cached) or its answer cannot be
            parsed.
        """
        formula = self._entries(molecule)[0].molecule
        name = molecule_dirname(formula)
        text = cached_text(
            API_URL.format(molecule=name), self.cache_dir / "api" / f"{name}.json", CATALOGUE_MAX_AGE_DAYS, refresh
        )
        try:
            return parse_exomol_api(json.loads(text))
        except (ValueError, AttributeError, TypeError) as exc:
            raise DownloadError(f"unexpected answer of the ExoMol API for {formula}: {exc}") from exc

    def find(self, molecule, isotopologue=None, dataset=None) -> Isotopologue:
        """Select an isotopologue and dataset.

        Without ``dataset`` the recommended one is used: from exomol.all, or for
        isotopologues not listed there from the ExoMol API. If the API has no
        recommended dataset either, the only available one is used; with several,
        :class:`DatasetChoiceError` lists them. An explicit ``dataset`` is checked
        against the API (skipped with a warning when the API cannot be reached).

        Parameters
        ----------
        molecule : str
            Molecule formula or name; it must be in exomol.all.
        isotopologue : str or None, optional
            Iso slug, e.g. ``"29Si-16O"`` (an exact match is preferred, otherwise case
            is ignored). None selects the main isotopologue (every atom with the mass
            number of :data:`~astrolinedata.species.DEFAULT_MASS_NUMBER`, e.g.
            ``1H2-16O``), or the first isotopologue of the molecule in exomol.all if
            none is listed.
        dataset : str or None, optional
            Dataset name (case is ignored when checked against the API). None selects
            the recommended dataset as described above.

        Returns
        -------
        Isotopologue
            The exomol.all entry if it matches the request, otherwise a new record with
            the chosen dataset; ``extra["recommended"]`` tells whether the dataset is
            the recommended one. For datasets not in exomol.all, ``version`` is None
            until :meth:`convert` reads it from the ``.def.json``.

        Raises
        ------
        NotFoundError
            If the molecule is not in exomol.all, the isotopologue has no line list in
            the API, the dataset does not exist, or the API is needed for the default
            dataset but cannot be reached.
        DatasetChoiceError
            If no dataset is given, the API marks none as recommended and not exactly
            one dataset has a states file.
        """
        entries = self._entries(molecule)
        formula = entries[0].molecule
        key = None if isotopologue is None else str(isotopologue).strip()
        if key is None:
            entry = next((e for e in entries if is_main_slug(e.iso_slug)), entries[0])
        else:
            hits = [e for e in entries if e.iso_slug == key] or [
                e for e in entries if e.iso_slug.casefold() == key.casefold()
            ]
            entry = hits[0] if hits else None
        if entry is not None and dataset in (None, entry.dataset):
            return entry  # recommended dataset from exomol.all, no API call needed

        slug = entry.iso_slug if entry is not None else key
        try:
            by_iso: dict[str, list[DatasetInfo]] | None = self.datasets(formula)
        except DownloadError as exc:
            if dataset is None:
                raise NotFoundError(
                    f"{slug} ({formula}) has no recommended dataset in the ExoMol master list, and the "
                    f"list of its datasets could not be fetched: {exc}"
                ) from exc
            logger.warning("cannot check the ExoMol dataset %r of %s: %s", dataset, slug, exc)
            by_iso = None

        recommended = False
        if by_iso is not None:
            slug = next((s for s in by_iso if s.casefold() == slug.casefold()), slug)
            options = by_iso.get(slug, [])
            if not options:
                avail = ", ".join(sorted(by_iso)) or "none"
                raise NotFoundError(
                    f"isotopologue {slug!r} of {formula} has no line list in ExoMol "
                    f"(isotopologues with line lists: {avail})"
                )
            if dataset is None:
                chosen = next((d for d in options if d.recommended), None)
                usable = [d for d in options if d.has_states]
                if chosen is None and len(usable) == 1:
                    chosen = usable[0]
                    logger.info("ExoMol has no recommended dataset for %s; using the only one, %s", slug, chosen.name)
                if chosen is None:
                    raise DatasetChoiceError(
                        f"ExoMol has no recommended dataset for {slug} ({formula}). Available datasets:\n"
                        f"{format_dataset_options(options)}\n"
                        f"Choose one with --dataset NAME (Python: dataset=\"NAME\").",
                        options,
                    )
            else:
                chosen = next((d for d in options if d.name.casefold() == dataset.casefold()), None)
                if chosen is None:
                    raise NotFoundError(
                        f"ExoMol has no dataset {dataset!r} for {slug} ({formula}). Available datasets:\n"
                        f"{format_dataset_options(options)}"
                    )
            dataset, recommended = chosen.name, chosen.recommended

        if entry is not None:
            if dataset == entry.dataset:
                return entry
            return replace(entry, dataset=dataset, version=None, extra={**entry.extra, "recommended": recommended})
        return Isotopologue(
            database=self.name,
            molecule=formula,
            iso_slug=slug,
            dataset=dataset,
            extra={"names": entries[0].extra.get("names", []), "recommended": recommended},
        )

    # ------------------------------------------------------------ download
    def _raw_dir(self, iso: Isotopologue) -> Path:
        """Raw cache directory ``<cache_dir>/<molecule dir>/<iso_slug>/<dataset>`` (``CH_p``, as PyExoCross)."""
        return self.cache_dir / molecule_dirname(iso.molecule) / iso.iso_slug / iso.dataset

    def _raw_problem(self, iso: Isotopologue, nu_range: NuRange | None = None) -> str | None:
        """Why the cached raw data of ``iso`` is incomplete, or None if it is complete.

        Complete means: ``.def.json``, ``.states.bz2`` and ``.pf`` exist, and

        * without ``nu_range``: as many transition files of the current version
          (``<name>.trans.bz2`` or ``<name>__<lo>-<hi>.trans.bz2``) as the ``.def.json``
          announces (``number_of_transition_files``; at least one if it says nothing);
        * with ``nu_range``: the single transition file, or wavenumber segments that
          cover the range up to the dataset's ``max_wavenumber`` without a gap.
        """
        raw = self._raw_dir(iso)
        def_path = raw / f"{iso.name}.def.json"
        if not def_path.is_file():
            return f"{def_path.name} missing"
        for ext in ("states.bz2", "pf"):
            if not (raw / f"{iso.name}.{ext}").is_file():
                return f"{iso.name}.{ext} missing"
        files = trans_files(raw, iso.name)
        try:
            transitions = json.loads(def_path.read_text(encoding="utf-8"))["dataset"]["transitions"]
        except (ValueError, KeyError, TypeError):
            transitions = {}
        try:
            top = min(nu_range[1], float(transitions["max_wavenumber"])) if nu_range else math.inf
        except (KeyError, TypeError, ValueError):
            top = math.inf
        if nu_range is not None and files and not math.isinf(top):
            if any(f.name == f"{iso.name}.trans.bz2" for f in files):
                return None  # all transitions in one file
            pos = nu_range[0]
            for lo, hi in sorted((float(m.group(1)), float(m.group(2)))
                                 for m in (_SEGMENT_RE.search(f.name) for f in files)):
                if lo <= pos < hi:
                    pos = hi
            if pos < top:
                return f"no transition file for {pos:.10g}-{top:.10g} cm-1"
            return None
        try:
            expected = max(int(transitions["number_of_transition_files"]), 1)
        except (KeyError, TypeError, ValueError):
            expected = 1
        if len(files) < expected:
            return f"{len(files)} of {expected} transition files"
        return None

    def _dataset_info(self, iso: Isotopologue) -> DatasetInfo | None:
        """The API entry of the dataset of ``iso`` (file list); None if not available."""
        try:
            options = self.datasets(iso.molecule).get(iso.iso_slug, [])
        except DownloadError as exc:
            logger.warning("ExoMol %s: cannot read the dataset's file list (%s)", iso.name, exc)
            return None
        return next((d for d in options if d.name.casefold() == iso.dataset.casefold()), None)

    def _check_size(
        self,
        iso: Isotopologue,
        segments: list[tuple[float, float, str]] | None = None,
        needed: list[tuple[float, float, str]] | None = None,
    ) -> None:
        """Stop before downloading a dataset with more than ``exomol_max_transitions``.

        The number of transitions is read from the remote ``.def.json`` (a few kB). If
        it cannot be read, a warning is logged and the download goes ahead. If only
        ``needed`` of the dataset's wavenumber ``segments`` are to be downloaded and
        the whole dataset is above the limit, their share is estimated from the file
        sizes (one HEAD request per transition file).

        Raises
        ------
        TooLargeError
            If the dataset has more transitions than the limit (0 = no limit).
        """
        limit = self.config.exomol_max_transitions
        if not limit:
            return
        url = f"{dataset_url(iso.molecule, iso.iso_slug, iso.dataset)}{iso.name}.def.json"
        try:
            n = int(get_json(url)["dataset"]["transitions"]["number_of_transitions"])
        except (DownloadError, KeyError, TypeError, ValueError) as exc:
            logger.warning("ExoMol %s: cannot check the size before the download (%s)", iso.name, exc)
            return
        if n <= limit:
            return
        what = f"{iso.name} has {n:,} transitions"
        if segments and needed and len(needed) < len(segments):
            try:
                sizes = {url: content_length(url) for _, _, url in segments}
            except DownloadError as exc:
                logger.warning("ExoMol %s: cannot read the file sizes (%s)", iso.name, exc)
                sizes = {}
            if sizes and None not in sizes.values():
                n = round(n * sum(sizes[u] for _, _, u in needed) / sum(sizes.values()))
                if n <= limit:
                    return
                what = (f"the selected transition files of {iso.name} hold about {n:,} transitions "
                        "(estimated from the file sizes)")
        raise TooLargeError(
            f"{what} (about {n * PAR_BYTES_PER_LINE / 1e9:,.0f} GB as .par), more than the limit "
            f"of {limit:,} ([exomol] max_transitions). Select a wavenumber range (--numin/--numax), "
            "or download it anyway with --allow-large (Python: allow_large=True)."
        )

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the raw ExoMol data of ``iso`` with PyExoCross into the cache.

        PyExoCross (``pyexocross.download``, which uses ``wget``) fetches the dataset
        files into ``<cache_dir>/<molecule>/<iso_slug>/<dataset>/``; its output goes to a
        log file in ``<cache_dir>/logs/`` unless ``config.verbose`` is set. Afterwards
        ``astrolinedata_download.json`` in that directory records the download date and
        URL. Nothing is downloaded if the raw data is completely cached (``.def.json``,
        ``.states.bz2`` and all transition files the ``.def.json`` announces), unless
        ``force`` is set; an incomplete cache (e.g. an interrupted download) is
        downloaded again.

        Parameters
        ----------
        iso : Isotopologue
            ExoMol isotopologue and dataset (from :meth:`find`).
        force : bool, optional
            Download again even if the data is cached.

        Raises
        ------
        TooLargeError
            If a download is needed and the dataset has more transitions than
            ``config.exomol_max_transitions`` (see :meth:`_check_size`).
        ImportError
            If PyExoCross is not installed (only checked when a download is needed).
        astrolinedata.net.DownloadError
            If PyExoCross fails or the raw data is still incomplete afterwards.
        """
        raw = self._raw_dir(iso)
        problem = self._raw_problem(iso, nu_range)
        if problem is None and not force:
            logger.info("ExoMol %s: using cached data %s", iso.name, raw)
            return
        if problem is not None and raw.is_dir() and any(raw.iterdir()):
            logger.info("ExoMol %s: cache incomplete (%s), downloading again", iso.name, problem)
        config: dict = {"dataset": [iso.dataset]}
        segments = needed = None
        if nu_range is not None:
            info = self._dataset_info(iso)
            segments = info.segments() if info else []
            if segments:
                lo, hi = nu_range
                needed = [s for s in segments if s[0] < hi and s[1] > lo]
                if not needed:
                    raise NotFoundError(
                        f"{iso.name} has no transitions in {nu_range_suffix(nu_range)[2:]} cm-1 (its "
                        f"transition files cover {segments[0][0]:.10g}-{segments[-1][1]:.10g} cm-1)"
                    )
                # PyExoCross keeps the segments lying fully inside wn_range, so pass the
                # outer limits of all segments that overlap the selection
                config["wn_range"] = [needed[0][0], needed[-1][1]]
                logger.info(
                    "ExoMol %s: %d of %d transition files needed for %s cm-1",
                    iso.name, len(needed), len(segments), nu_range_suffix(nu_range)[2:],
                )
        self._check_size(iso, segments, needed)
        px = _pyexocross()
        log = self.log_path(f"download_{iso.name}")
        logger.info("ExoMol %s: downloading with PyExoCross ...", iso.name)
        try:
            with captured_output(log), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                px.download(
                    database="ExoMol",
                    file_path=str(self.cache_dir) + "/",
                    species_info={iso.molecule: {iso.iso_slug: config}},
                    download=True,
                )
        except Exception as exc:
            raise DownloadError(f"PyExoCross download failed for {iso.name}: {exc} (log: {log})") from exc
        problem = self._raw_problem(iso, nu_range)
        if problem is not None:
            raise DownloadError(f"ExoMol download of {iso.name} incomplete: {problem} (log: {log})")
        info = {"date": now_iso(), "url": dataset_url(iso.molecule, iso.iso_slug, iso.dataset)}
        (raw / "astrolinedata_download.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")

    # ------------------------------------------------------------ convert
    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Convert the cached ExoMol data of ``iso`` with PyExoCross.

        PyExoCross runs in ``<cache_dir>/_work/<iso_slug>__<dataset>/`` (removed
        afterwards): ``pyexocross.conversion`` writes the HITRAN ``.par`` with the
        quantum numbers chosen by :func:`select_quanta` and M/I = :data:`SPECIES_ID`.
        The ``.par`` is moved to the output directory unchanged. The partition function
        is the dataset's ``.pf`` file (:func:`read_exomol_pf`), interpolated linearly
        onto the part of ``config.pf_grid()`` within its range (no extrapolation), as
        ExoMol recommends; PyExoCross takes Q(296 K) for the intensities from the same
        file. The ``.def.json`` is copied next to the output. Lines that are not 160 characters
        long are kept with a warning. Then the metadata (``abundance_scaled = False``,
        dataset version, mass and formula from the ``.def.json``, quanta layout,
        broadening defaults, references, ...) and the configured output format are
        written (see :meth:`Backend.convert`).

        Parameters
        ----------
        iso : Isotopologue
            ExoMol isotopologue whose data has been downloaded.
        nu_range : tuple of float or None, optional
            Wavenumber selection, passed to PyExoCross (``conversion_min_freq``,
            ``conversion_max_freq``); the files are named with the range
            (:meth:`~astrolinedata.backends.base.Backend.output_paths`).
        smin : float or None, optional
            Intensity cutoff, passed to PyExoCross (``conversion_threshold``): only
            lines with S(296 K) >= ``smin`` are kept (S as PyExoCross computes it, not
            scaled with an abundance). PyExoCross drops the weaker lines chunk by
            chunk, but reading the states and transitions still takes about the same
            time and memory as without a cutoff. The file names get the cutoff too.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the raw data is not in the cache.
        ValueError
            If the ``.pf`` file cannot be read or has no values on the configured
            grid, or no line is selected.
        ImportError
            If PyExoCross is not installed.
        RuntimeError
            If PyExoCross fails or does not write the ``.par`` file.
        """
        problem = self._raw_problem(iso, nu_range)
        if problem is not None:
            raise FileNotFoundError(f"cached ExoMol data of {iso.name} incomplete ({problem}); download first")
        raw = self._raw_dir(iso)
        definition = json.loads((raw / f"{iso.name}.def.json").read_text(encoding="utf-8"))
        dl_path = raw / "astrolinedata_download.json"
        dl = json.loads(dl_path.read_text(encoding="utf-8")) if dl_path.is_file() else {}

        pf_file = raw / f"{iso.name}.pf"
        t_native, q_native = read_exomol_pf(pf_file)
        temps, q = tabulated_pf_on_grid(t_native, q_native, self.config.pf_grid())
        if not temps:
            raise ValueError(
                f"{pf_file.name} covers {t_native[0]:g}-{t_native[-1]:g} K: no point of the "
                "configured partition-function grid lies in it"
            )

        work = self.cache_dir / "_work" / (iso.name + selection_suffix(nu_range, smin))
        if work.exists():
            shutil.rmtree(work)
        work.mkdir(parents=True)
        px = _pyexocross()
        log = self.log_path(f"convert_{iso.name}")
        common = dict(
            database="ExoMol",
            # the directory name (CH_p): PyExoCross reads <read_path>/<molecule>/..., while
            # its download writes CH+ as CH_p
            molecule=molecule_dirname(iso.molecule),
            isotopologue=iso.iso_slug,
            dataset=iso.dataset,
            species_id=SPECIES_ID,
            read_path=str(self.cache_dir) + "/",
            save_path=str(work) + "/",
            cache=self.config.exomol_pyexocross_cache,  # "parquet": see docs/sources.md
        )
        quanta = select_quanta(definition)
        qn_options = quanta.pyexocross_options()
        range_options: dict = {}
        if nu_range is not None:
            range_options["conversion_min_freq"] = nu_range[0]
            if not math.isinf(nu_range[1]):
                range_options["conversion_max_freq"] = nu_range[1]
        if smin is not None:
            range_options["conversion_threshold"] = smin
        logger.info("ExoMol %s: converting with PyExoCross ...", iso.name)
        logger.debug("ExoMol %s: quanta global=%s local=%s", iso.name, quanta.global_, quanta.local)
        casts: list[tuple[str, str, str]] = []
        try:
            with (
                status_line(log, PyExoCrossStatus()),
                captured_output(log),
                warnings.catch_warnings(),
                _consistent_parquet_chunks(casts),
            ):
                warnings.simplefilter("ignore")
                px.conversion(conversion_format="HITRAN", **common, **qn_options, **range_options)
        except Exception as exc:
            raise RuntimeError(f"PyExoCross conversion failed for {iso.name}: {exc} (log: {log})") from exc
        finally:
            if casts:
                logger.debug("ExoMol %s: PyExoCross range cache, cast columns: %s", iso.name, casts)
        missing_states = _missing_states_note(raw, definition, casts)
        if missing_states:
            logger.warning("ExoMol %s: %s", iso.name, missing_states)

        src_par = work / "conversion" / "ExoMol2HITRAN" / f"{iso.name}.par"
        if not src_par.is_file():
            raise RuntimeError(f"PyExoCross did not write {src_par} (log: {log})")
        _check_pyexocross_par(src_par, iso.name, log)  # before an earlier output is replaced

        paths = self.output_paths(iso, nu_range, smin)
        existing = self._existing_outputs(paths)
        paths["par"].parent.mkdir(parents=True, exist_ok=True)
        shutil.move(src_par, paths["par"])
        # ExoMol's own format (F15.4, Tennyson et al. 2016, Table 23): the file's values
        # are kept exactly; the FITS file gets the same numbers as the .pf
        write_pf(paths["pf"], temps, q, fmt="{:8.1f} {:15.4f}")
        temps, q = read_pf(paths["pf"])
        def_copy = paths["par"].with_name(f"{iso.name}.def.json")
        shutil.copyfile(raw / f"{iso.name}.def.json", def_copy)
        shutil.rmtree(work)

        check = check_par(paths["par"])
        if check.n_lines == 0 and (nu_range is not None or smin is not None):
            for ext in ("par", "pf"):
                paths[ext].unlink(missing_ok=True)
            raise ValueError(f"{iso.name} has no lines {describe_selection(nu_range, smin)}")
        dataset_info = definition.get("dataset", {})
        iso_info = definition.get("isotopologue", {})
        iso = replace(
            iso,
            version=str(dataset_info.get("version", iso.version)),
            mass=iso_info.get("mass_in_Da", iso.mass),
            formula=iso_info.get("iso_formula", iso.formula),
        )
        doi = dataset_info.get("doi")
        meta = base_metadata(iso)
        meta.update(
            {
                "abundance_scaled": False,
                "n_lines": check.n_lines,
                "wl_min": check.wl_min,
                "wl_max": check.wl_max,
                "nu_range": nu_range_metadata(nu_range),
                "smin": smin,
                "files": {"def": def_copy.name},
                "recommended_dataset": bool(iso.extra.get("recommended", False)),
                "line_list": {
                    "source": "ExoMol, converted to HITRAN .par by PyExoCross (unchanged)",
                    "tool_version": _pyexocross_version(),
                    "species_id": SPECIES_ID,
                    "intensity_reference_temperature": 296.0,
                    "broadening_defaults": definition.get("broad"),
                    "quanta": quanta.as_metadata(),
                    "n_transitions_exomol": dataset_info.get("transitions", {}).get("number_of_transitions"),
                },
                "partition_function": {
                    "source": "ExoMol .pf file of the dataset (interpolated linearly onto the grid)",
                    "file": pf_file.name,
                    "url": f"{dataset_url(iso.molecule, iso.iso_slug, iso.dataset)}{pf_file.name}",
                    "tmin": float(temps[0]),
                    "tmax": float(temps[-1]),
                    "tstep": self.config.pf_tstep,
                    "n": len(temps),
                    "native_tmin": float(t_native[0]),
                    "native_tmax": float(t_native[-1]),
                    "dataset_max_temperature": dataset_info.get("max_temperature"),
                },
                "download": {"date": dl.get("date"), "url": dl.get("url")},
                "references": [reference("Tennyson2024")]
                + ([dataset_reference(f"ExoMol_{iso.name}", doi, f"ExoMol line list {iso.dataset} ({iso.iso_slug})")] if doi else [])
                + [reference("Zhang2024")],
            }
        )
        if missing_states:
            meta["line_list"]["warning"] = missing_states
        json_path = self._write_outputs(paths, meta, temps, q, existing)
        logger.info("ExoMol %s: wrote %s (%s)", iso.name, json_path.with_suffix(""), meta["output_format"])
        return json_path

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Report ExoMol changes since the local data was downloaded.

        For every converted isotopologue, the remote ``.def.json`` is fetched (one
        request per file, no cache) and its dataset version compared with the local
        ``database_version``. exomol.all is fetched (no cache) to find isotopologues
        whose local dataset is not among the datasets ExoMol recommends (exomol.all can
        list several for one isotopologue; the report names the first one, which a new
        download would use). Line data is not downloaded.

        Returns
        -------
        list of UpdateInfo
            One item per new dataset version (``local_version``, ``remote_version``
            and ``date`` = remote version), per local dataset without a recorded
            version (``remote_version`` only), per changed recommendation
            (``remote_version`` = version of the recommended dataset), and per check
            that failed (exomol.all or a ``.def.json`` not readable). Empty if there is
            no local ExoMol data (then nothing is fetched).
        """
        local = self.local_metadata()
        if not local:
            return []
        reports: list[UpdateInfo] = []
        try:
            text = get_text(MASTER_URL)
            _, entries = parse_exomol_all(text)
        except (DownloadError, ValueError) as exc:
            entries = []
            reports.append(UpdateInfo(database=self.name, title="Could not read exomol.all", details=str(exc)))
        # exomol.all can recommend several datasets for one isotopologue (CO: 4thplus and
        # Li2015); find() uses the first one, so keep them all in file order
        recommended: dict[str, list[Isotopologue]] = {}
        for e in entries:
            recommended.setdefault(e.iso_slug, []).append(e)

        for _, meta in local:
            molecule, slug, dataset = meta["molecule"], meta["isotopologue"], meta["dataset"]
            name = f"{slug}__{dataset}"
            url = f"{dataset_url(molecule, slug, dataset)}{name}.def.json"
            try:
                remote_version = str(get_json(url)["dataset"]["version"])
            except (DownloadError, KeyError, TypeError) as exc:
                reports.append(
                    UpdateInfo(database=self.name, title=f"Could not check {name}", details=str(exc), species=[name])
                )
                continue
            local_version = meta.get("database_version")
            if local_version in (None, ""):
                # nothing to compare with: say so instead of claiming a new version
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"Unknown local version of the ExoMol dataset {dataset} for {slug}",
                        details="the metadata has no database_version; download it again to record it",
                        species=[name],
                        remote_version=remote_version,
                    )
                )
            elif str(local_version) != remote_version:
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"New version of the ExoMol dataset {dataset} for {slug}",
                        date=remote_version,
                        species=[name],
                        local_version=str(local_version),
                        remote_version=remote_version,
                    )
                )
            recs = [r for r in recommended.get(slug, []) if molecule_matches(molecule, r.molecule)]
            if recs and dataset not in {r.dataset for r in recs}:
                rec = recs[0]  # the dataset a new download would use
                details = f"local dataset: {dataset}"
                if len(recs) > 1:
                    details += "; also recommended: " + ", ".join(r.dataset for r in recs[1:])
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"ExoMol recommends the dataset {rec.dataset} for {slug}",
                        details=details,
                        species=[name],
                        remote_version=rec.version,
                    )
                )
        return reports
