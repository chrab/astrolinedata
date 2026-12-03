"""HITRAN backend.

This module contains :class:`HitranBackend` and the parsers for the HITRAN web pages it
reads (:func:`parse_iso_meta`, :func:`parse_editions`, :func:`parse_news`,
:func:`mentions_molecule`). All cache paths below are relative to the HITRAN cache
directory ``<cache_dir>/hitran/``.

Data flow:

* Catalogue: the iso-meta page https://hitran.org/docs/iso-meta/ (cached 30 days).
  It gives the HITRAN ids, formula, AFGL code, abundance, molar mass, Q(296 K),
  q-file link and g_i of every isotopologue. Cached as ``iso_meta.html``; if the page
  cannot be fetched, a stale copy is used.
* Line lists: the HITRAN line-by-line API (``/lbl/api``), which returns the native
  160-character records. They are stored unchanged (intensities include the natural
  isotopic abundance, as in HITRAN). No API key is needed for this endpoint.
  One request per isotopologue (by global id, 0 to 10^6 cm-1), streamed with
  ``requests`` and validated (160 characters per line, M/I prefix, byte count), with
  up to :data:`DOWNLOAD_ATTEMPTS` attempts. Cached as ``lines/<global_id>.par`` with
  ``lines/<global_id>.json`` (URL, date, bytes, number of lines).
* Partition functions: HAPI ``partitionSum`` (TIPS_2025, default) or the HITRAN
  ``q<N>.txt`` files, on the configured grid cut to the native TIPS range
  (HAPI does not extrapolate). If HAPI has no data for an isotopologue, the q file is
  used instead. q files are cached as ``q/q<global_id>.txt`` (30 days) and
  interpolated linearly onto the grid.
* Conversion: the cached ``.par`` is copied unchanged to the output directory, the
  partition function is written as ``.pf`` and the metadata is added (see
  :meth:`HitranBackend.convert`).
* Updates: HITRAN edition and the "Database Updates" panel on the home page.
"""

from __future__ import annotations

import html as htmllib
import importlib
import json
import math
import re
import shutil
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

import numpy as np
import requests

from ..formats.par import PAR_LINE_LENGTH, check_par, filter_par, iso_code
from ..formats.pf import write_pf
from ..log import logger, quiet_import
from ..metadata import base_metadata, now_iso
from ..net import TIMEOUT, USER_AGENT, DownloadError, cached_text, get_text
from ..references import reference
from ..species import Isotopologue, html_to_text, hitran_formula_to_slug, molecule_dirname
from .base import (
    Backend,
    NotFoundError,
    NuRange,
    UpdateInfo,
    describe_selection,
    nu_range_metadata,
    tabulated_pf_on_grid,
)

#: Current HITRAN edition; the only dataset name of the HITRAN backend.
EDITION = "HITRAN2024"
#: HITRAN home page, read by the update check (edition names and "Database Updates").
HOME_URL = "https://hitran.org/"
#: Page with the isotopologue metadata, used as the catalogue.
ISO_META_URL = "https://hitran.org/docs/iso-meta/"
#: HITRAN line-by-line API that returns the native 160-character records.
LBL_URL = "https://hitran.org/lbl/api"
#: Partition-function file of one isotopologue (``gid`` = HITRAN global id); used when
#: the iso-meta page has no link.
Q_URL = "https://hitran.org/data/Q/q{gid}.txt"
#: Wavenumber range [cm-1] requested from the line API (the full line list).
NU_MIN, NU_MAX = 0.0, 1.0e6
#: Maximum age [days] of the cached iso-meta page and q files before they are fetched
#: again.
CATALOGUE_MAX_AGE_DAYS = 30.0
#: Number of attempts for a line-list download (no retry for 403/404 answers).
DOWNLOAD_ATTEMPTS = 3

#: Common names used to recognise molecules in the free-text "Database Updates" panel
#: (molecule formula -> lower-case names), see :func:`mentions_molecule`.
#:
#: :meta hide-value:
COMMON_NAMES: dict[str, tuple[str, ...]] = {
    "H2O": ("water",), "CO2": ("carbon dioxide",), "O3": ("ozone",),
    "N2O": ("nitrous oxide",), "CO": ("carbon monoxide",), "CH4": ("methane",),
    "O2": ("molecular oxygen",), "NO": ("nitric oxide", "nitrogen monoxide"),
    "SO2": ("sulfur dioxide",), "NO2": ("nitrogen dioxide",), "NH3": ("ammonia",),
    "HNO3": ("nitric acid",), "OH": ("hydroxyl",), "HF": ("hydrogen fluoride",),
    "HCl": ("hydrogen chloride",), "HBr": ("hydrogen bromide",), "HI": ("hydrogen iodide",),
    "OCS": ("carbonyl sulfide",), "H2CO": ("formaldehyde",), "N2": ("molecular nitrogen",),
    "HCN": ("hydrogen cyanide",), "C2H2": ("acetylene",), "C2H6": ("ethane",),
    "PH3": ("phosphine",), "H2S": ("hydrogen sulfide",), "HCOOH": ("formic acid",),
    "O": ("atomic oxygen",), "C2H4": ("ethylene",), "CH3OH": ("methanol",),
    "H2": ("molecular hydrogen",), "CS": ("carbon monosulfide",), "SO": ("sulfur monoxide",),
    "H2O2": ("hydrogen peroxide",), "SF6": ("sulfur hexafluoride",), "CS2": ("carbon disulfide",),
}

_H4 = re.compile(r"<h4[^>]*>\s*(\d+)\s*:\s*(.*?)</h4>", re.S)
_ROW = re.compile(r"<tr[^>]*>(.*?)</tr>", re.S)
_CELL = re.compile(r"<td[^>]*>(.*?)</td>", re.S)
_SCI = re.compile(r"([0-9.]+)\s*[×x]\s*10\s*<sup>\s*([−+-]?\d+)\s*</sup>", re.S)


# ---------------------------------------------------------------------------- parsing
def _parse_number(fragment: str) -> float | None:
    """Parse '9.97317&nbsp;&times;&nbsp;10<sup>-1</sup>' or plain numbers.

    Returns None if the fragment is not a number.
    """
    text = htmllib.unescape(fragment)
    m = _SCI.search(text)
    if m:
        return float(m.group(1)) * 10.0 ** int(m.group(2).replace("−", "-"))
    plain = html_to_text(fragment).replace(",", "").replace("−", "-")
    try:
        return float(plain)
    except ValueError:
        return None


def parse_iso_meta(text: str) -> list[Isotopologue]:
    """Parse the HITRAN iso-meta page into isotopologue records.

    Each molecule is an ``<h4>`` heading ``"<molecule id>: <molecule>"`` followed by a
    table with one row per isotopologue. Rows with fewer than 9 cells or without
    numeric ids are skipped.

    Parameters
    ----------
    text : str
        HTML of https://hitran.org/docs/iso-meta/.

    Returns
    -------
    list of Isotopologue
        One :class:`~astrolinedata.species.Isotopologue` per table row, in page order,
        with ``database="hitran"``, ``dataset`` and ``version`` = :data:`EDITION`, the
        HITRAN ids (``mol_id``, ``local_iso_id``, ``global_id``, ``afgl``), ``formula``,
        ``mass`` [Da], ``abundance`` and ``g_i``. ``extra`` holds ``"q296"`` (Q at
        296 K, or None) and ``"q_url"`` (URL of the q file). Values that cannot be
        parsed are None.

    Notes
    -----
    * Local isotopologue id 0 on the page means 10.
    * ``iso_slug`` is derived from the HITRAN formula; if that fails, it is
      ``<molecule>_<AFGL code>`` (or ``<molecule>_<local id>`` without AFGL code).
    """
    heads = list(_H4.finditer(text))
    out: list[Isotopologue] = []
    for k, head in enumerate(heads):
        end = heads[k + 1].start() if k + 1 < len(heads) else len(text)
        mol_id = int(head.group(1))
        molecule = html_to_text(head.group(2))
        for row in _ROW.finditer(text, head.end(), end):
            cells = _CELL.findall(row.group(1))
            if len(cells) < 9:
                continue
            try:
                global_id = int(html_to_text(cells[0]))
                local_id = int(html_to_text(cells[1]))
            except ValueError:
                continue
            if local_id == 0:  # HITRAN writes isotopologue 10 as "0"
                local_id = 10
            afgl = html_to_text(cells[3])
            try:
                slug = hitran_formula_to_slug(cells[2])
            except ValueError as exc:
                logger.debug("HITRAN catalogue: %s", exc)
                slug = f"{molecule_dirname(molecule)}_{afgl or local_id}"
            href = re.search(r'href="([^"]+)"', cells[7])
            q_url = Q_URL.format(gid=global_id)
            if href:
                q_url = href.group(1)
                if q_url.startswith("/"):
                    q_url = "https://hitran.org" + q_url
            out.append(
                Isotopologue(
                    database="hitran",
                    molecule=molecule,
                    iso_slug=slug,
                    dataset=EDITION,
                    formula=html_to_text(cells[2]),
                    version=EDITION,
                    mass=_parse_number(cells[5]),
                    abundance=_parse_number(cells[4]),
                    g_i=_parse_number(cells[8]),
                    mol_id=mol_id,
                    local_iso_id=local_id,
                    global_id=global_id,
                    afgl=afgl or None,
                    extra={"q296": _parse_number(cells[6]), "q_url": q_url},
                )
            )
    return out


def parse_editions(text: str) -> list[str]:
    """Years of all HITRAN editions (``HITRANyyyy``) mentioned on a page, sorted.

    Parameters
    ----------
    text : str
        Page text (HTML).

    Returns
    -------
    list of str
        The distinct four-digit years, e.g. ``["2020", "2024"]`` (without the
        ``HITRAN`` prefix), sorted; the last one is the newest edition.
    """
    return sorted(set(re.findall(r"HITRAN(\d{4})", text)))


def parse_news(text: str) -> list[dict]:
    """Entries of the "Database Updates" panel on the HITRAN home page.

    Returns dicts with ``year``, ``month``, ``title`` and ``details``. Only the
    section after the "Database Updates" heading is used (the page has a general
    news panel with the same markup); an empty list means the panel was not found.

    Parameters
    ----------
    text : str
        HTML of the HITRAN home page.

    Returns
    -------
    list of dict
        One dict per ``news-section`` entry, in page order: ``year`` and ``month``
        (int, from the heading ``"Mon YYYY | title"``), ``title`` (str) and ``details``
        (str, the entry text with whitespace collapsed). Entries without a heading or a
        readable date are skipped.
    """
    head = re.search(r"<h3[^>]*>\s*Database Updates\s*</h3>", text, re.I)
    if head is None:
        return []
    end = re.search(r"<h3[^>]*>", text[head.end() :])
    text = text[head.end() : head.end() + end.start()] if end else text[head.end() :]
    starts = [m.start() for m in re.finditer(r'<div class="news-section"', text)]
    entries = []
    for k, start in enumerate(starts):
        block = text[start : starts[k + 1] if k + 1 < len(starts) else len(text)]
        h4 = re.search(r"<h4[^>]*>(.*?)</h4>", block, re.S)
        if not h4:
            continue
        heading = html_to_text(h4.group(1))
        date_part, _, title = heading.partition("|")
        try:
            date = datetime.strptime(date_part.strip()[:8].strip(), "%b %Y")
        except ValueError:
            m = re.search(r"([A-Z][a-z]{2})[a-z]*\s+(\d{4})", date_part)
            if not m:
                continue
            date = datetime.strptime(f"{m.group(1)} {m.group(2)}", "%b %Y")
        content = re.search(r'<div class="news-content">(.*?)(?:<div class="date-footer"|$)', block, re.S)
        details = " ".join(html_to_text(content.group(1)).split()) if content else ""
        entries.append(
            {"year": date.year, "month": date.month, "title": title.strip(), "details": details}
        )
    return entries


def mentions_molecule(text: str, molecule: str) -> bool:
    """Best-effort check whether a free-text update entry concerns ``molecule``.

    True if ``text`` contains the formula as a separate word (case-sensitive, not
    preceded or followed by a letter or digit) or one of the common names of the
    molecule in :data:`COMMON_NAMES` (case-insensitive substring).

    Parameters
    ----------
    text : str
        Plain text of the entry (title and details).
    molecule : str
        HITRAN molecule formula, e.g. ``"H2O"``.

    Returns
    -------
    bool
        Whether the molecule seems to be mentioned.
    """
    if re.search(rf"(?<![A-Za-z0-9]){re.escape(molecule)}(?![A-Za-z0-9])", text):
        return True
    lower = text.lower()
    return any(name in lower for name in COMMON_NAMES.get(molecule, ()))


# ---------------------------------------------------------------------------- backend
class HitranBackend(Backend):
    """Backend for the HITRAN database (current edition :data:`EDITION`).

    Isotopologues are identified by molecule (formula or HITRAN molecule id) and
    isotopologue (local id, iso slug, AFGL code or HITRAN formula). The only dataset is
    :data:`EDITION`. See the module description for the data flow.

    Parameters
    ----------
    config : Config
        Configuration (:class:`~astrolinedata.config.Config`); this backend uses the
        directories, the partition-function grid, ``hitran_q_source`` and the output
        format.

    Attributes
    ----------
    name : str
        ``"hitran"``.
    config : Config
        The configuration passed to the constructor.

    Examples
    --------
    >>> from astrolinedata.config import load_config
    >>> backend = HitranBackend(load_config())  # doctest: +SKIP
    >>> iso = backend.find("CO", "13C-16O")  # doctest: +SKIP
    >>> backend.fetch(iso)  # doctest: +SKIP
    """

    name = "hitran"

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """All HITRAN isotopologues, from the iso-meta page.

        The page is read from the cache if it is younger than
        :data:`CATALOGUE_MAX_AGE_DAYS` and fetched otherwise; the parsed list is kept in
        memory for later calls.

        Parameters
        ----------
        refresh : bool, optional
            Fetch the page again and parse it, even if it is cached.

        Returns
        -------
        list of Isotopologue
            See :func:`parse_iso_meta`.

        Raises
        ------
        astrolinedata.net.DownloadError
            If the page cannot be fetched and is not cached, or contains no
            isotopologues (e.g. because the layout changed).
        """
        if self._catalogue is None or refresh:
            text = cached_text(
                ISO_META_URL, self.cache_dir / "iso_meta.html", CATALOGUE_MAX_AGE_DAYS, refresh
            )
            entries = parse_iso_meta(text)
            if not entries:
                raise DownloadError(
                    f"no isotopologues found on {ISO_META_URL}; the page layout may have "
                    "changed (try refresh=True / --refresh)"
                )
            self._catalogue = entries
        return self._catalogue

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Isotopologues of one molecule, or of all molecules.

        Like :meth:`Backend.list_species`, but a number is taken as the HITRAN molecule
        id (``"5"`` = CO).

        Parameters
        ----------
        molecule : str or None, optional
            Molecule formula or HITRAN molecule id. None lists all isotopologues.
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of Isotopologue
            Matching catalogue entries; empty if the molecule is unknown.
        """
        if molecule is not None and molecule.strip().isdigit():
            mol_id = int(molecule)
            return [e for e in self.catalogue(refresh) if e.mol_id == mol_id]
        return super().list_species(molecule, refresh)

    def find(self, molecule, isotopologue=None, dataset=None) -> Isotopologue:
        """Select one HITRAN isotopologue.

        Parameters
        ----------
        molecule : str or int
            Molecule formula (e.g. ``"CO"``) or HITRAN molecule id.
        isotopologue : str or int or None, optional
            A number up to 35 is the HITRAN local isotopologue id (1 = most abundant);
            anything else is compared with the iso slug (``"13C-16O"``), the AFGL code
            (``"36"``) and the HITRAN formula. None selects the isotopologue with the
            lowest local id, i.e. the most abundant one.
        dataset : str or None, optional
            None or :data:`EDITION`; HITRAN has no other datasets.

        Returns
        -------
        Isotopologue
            The catalogue entry (the first one if several match).

        Raises
        ------
        NotFoundError
            If ``dataset`` is not :data:`EDITION`, or the molecule or isotopologue is not
            in the catalogue (the message lists the available isotopologues).

        Notes
        -----
        AFGL codes up to 35 are read as local ids; use the iso slug for these.
        """
        if dataset is not None and str(dataset).upper() != EDITION.upper():
            raise NotFoundError(f"HITRAN only provides the dataset {EDITION}, not {dataset!r}")
        entries = self.list_species(str(molecule))
        if not entries:
            raise NotFoundError(
                f"molecule {molecule!r} not found in HITRAN (see `astrolinedata list hitran`)"
            )
        if isotopologue is None:
            return min(entries, key=lambda e: e.local_iso_id or 99)
        key = str(isotopologue).strip()
        if key.isdigit() and int(key) <= 35:
            hits = [e for e in entries if e.local_iso_id == int(key)]
        else:
            hits = [e for e in entries if key in (e.iso_slug, e.afgl, e.formula)]
        if not hits:
            avail = ", ".join(f"{e.local_iso_id}={e.iso_slug}" for e in entries)
            raise NotFoundError(f"isotopologue {isotopologue!r} of {molecule} not in HITRAN; available: {avail}")
        return hits[0]

    # ------------------------------------------------------------ download
    def _lines_path(self, iso: Isotopologue) -> Path:
        """Cache path of the raw line list: ``<cache_dir>/lines/<global_id>.par``."""
        return self.cache_dir / "lines" / f"{iso.global_id}.par"

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the line list of ``iso`` from the HITRAN line API into the cache.

        All lines of the isotopologue (:data:`NU_MIN` to :data:`NU_MAX`) are requested
        with its global id and written unchanged to ``<cache_dir>/lines/<global_id>.par``
        (via a temporary ``.part`` file). The download is checked: every line must be
        160 characters long and start with the molecule and isotopologue id of ``iso``,
        and the size must agree with the announced length, if any. Failed attempts are repeated
        up to :data:`DOWNLOAD_ATTEMPTS` times. ``<global_id>.json`` next to it records the
        URL, download date, size in bytes and number of lines. Nothing is downloaded if
        both files exist, unless ``force`` is set. The partition function is not
        downloaded here (see :meth:`partition_function`).

        Parameters
        ----------
        iso : Isotopologue
            HITRAN isotopologue (from :meth:`find`), with ``global_id``, ``mol_id`` and
            ``local_iso_id`` set.
        force : bool, optional
            Download again even if the line list is cached.
        nu_range : tuple of float or None, optional
            Ignored: the whole line list is downloaded and cached (at most some 10 MB);
            :meth:`convert` selects the range.

        Raises
        ------
        astrolinedata.net.DownloadError
            If the download fails (immediately for HTTP 403/404, otherwise after the
            last attempt), the data is invalid or incomplete, or no lines are returned.
        """
        dest = self._lines_path(iso)
        info_path = dest.with_suffix(".json")
        if dest.is_file() and info_path.is_file() and not force:
            logger.info("HITRAN %s: using cached lines %s", iso.iso_slug, dest)
            return
        url = f"{LBL_URL}?iso_ids_list={iso.global_id}&numin={NU_MIN:.0f}&numax={NU_MAX:.0f}"
        logger.info("HITRAN %s: downloading lines ...", iso.iso_slug)
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
        try:
            for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
                try:
                    received, claimed = _http_download(url, tmp)
                    n_lines = _validate_lines(tmp, iso, received, claimed)
                    break
                except _FatalDownloadError:
                    raise
                except DownloadError as exc:
                    if attempt == DOWNLOAD_ATTEMPTS:
                        raise
                    logger.warning(
                        "HITRAN %s: %s; retrying (%d/%d)", iso.iso_slug, exc, attempt + 1, DOWNLOAD_ATTEMPTS
                    )
        except BaseException:
            tmp.unlink(missing_ok=True)  # no partial download left in the cache
            raise
        tmp.replace(dest)
        info = {"url": url, "date": now_iso(), "bytes": received, "n_lines": n_lines}
        info_path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        logger.info("HITRAN %s: %d lines", iso.iso_slug, n_lines)

    # ------------------------------------------------------------ partition function
    def partition_function(self, iso: Isotopologue) -> tuple[list[float], list[float], dict]:
        """Q(T) on the configured grid, cut to the native range. Returns (T, Q, info).

        The source is ``config.hitran_q_source``: ``"hapi"`` uses HAPI ``partitionSum``
        (TIPS_2025) at the grid temperatures within the native TIPS range; if HAPI has
        no data for the isotopologue, a warning is logged and the q file is used. The q
        file (link from the iso-meta page, cached for :data:`CATALOGUE_MAX_AGE_DAYS`) is
        interpolated linearly onto the grid temperatures within its range.

        Parameters
        ----------
        iso : Isotopologue
            HITRAN isotopologue with ``mol_id``, ``local_iso_id`` and ``global_id``.

        Returns
        -------
        temperatures : list of float
            Grid temperatures [K] within the native range of the source (may be
            empty if the grid lies outside it).
        q : list of float
            Partition function at these temperatures.
        info : dict
            ``source`` (str), ``native_tmin`` and ``native_tmax`` (float, [K]), plus
            ``tool_version`` (HAPI version or None) for HAPI or ``url`` for the q file.

        Raises
        ------
        astrolinedata.net.DownloadError
            If the q file is needed but cannot be fetched and is not cached.
        """
        grid = self.config.pf_grid()
        if self.config.hitran_q_source == "hapi":
            try:
                return self._pf_hapi(iso, grid)
            except NotFoundError as exc:
                logger.warning("%s; falling back to the HITRAN q-file", exc)
        return self._pf_qfile(iso, grid)

    def _pf_hapi(self, iso, grid):
        """Q(T) from HAPI ``partitionSum`` on the part of ``grid`` in the TIPS range.

        Raises :class:`NotFoundError` if TIPS_2025 has no data for the isotopologue.
        """
        with quiet_import():
            hapi = importlib.import_module("hapi.hapi")
        key = (iso.mol_id, iso.local_iso_id)
        native = hapi.TIPS_2025_ISOT_HASH.get(key)
        if native is None:
            raise NotFoundError(f"HAPI TIPS_2025 has no data for M={key[0]} I={key[1]}")
        tmin, tmax = float(np.min(native)), float(np.max(native))
        temps = [t for t in grid if tmin <= t <= tmax]
        q = [float(hapi.partitionSum(iso.mol_id, iso.local_iso_id, t)) for t in temps]
        try:
            hapi_version = pkg_version("hitran-api")
        except PackageNotFoundError:
            hapi_version = None
        info = {
            "source": "HAPI partitionSum (TIPS_2025)",
            "tool_version": hapi_version,
            "native_tmin": tmin,
            "native_tmax": tmax,
        }
        return temps, q, info

    def _pf_qfile(self, iso, grid):
        """Q(T) from the cached HITRAN q file, interpolated linearly onto ``grid``."""
        url = iso.extra.get("q_url") or Q_URL.format(gid=iso.global_id)
        text = cached_text(url, self.cache_dir / "q" / f"q{iso.global_id}.txt", CATALOGUE_MAX_AGE_DAYS)
        rows = [line.split() for line in text.splitlines() if line.strip()]
        try:
            data = np.array([[float(r[0]), float(r[1])] for r in rows if len(r) >= 2])
        except ValueError as exc:
            raise ValueError(f"cannot read the HITRAN q file {url}: {exc}") from exc
        if data.shape[0] < 2:
            raise ValueError(f"the HITRAN q file {url} has fewer than two T, Q rows")
        tmin, tmax = float(data[0, 0]), float(data[-1, 0])
        temps, q = tabulated_pf_on_grid(data[:, 0], data[:, 1], grid)
        info = {"source": "HITRAN q-file", "url": url, "native_tmin": tmin, "native_tmax": tmax}
        return temps, q, info

    # ------------------------------------------------------------ convert
    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Write the common-format files of ``iso`` from the cached line list.

        The cached ``.par`` is copied unchanged to the output directory and checked
        (every line 160 characters). The partition function from
        :meth:`partition_function` is written as ``.pf``. The metadata records, besides
        the common fields, ``abundance_scaled = True`` (HITRAN intensities include the
        natural abundance), the number of lines, Q(296 K) from the catalogue, the
        line-list and partition-function sources, the download information and the
        references. Then the configured output format is written (see
        :meth:`Backend.convert`).

        Parameters
        ----------
        iso : Isotopologue
            HITRAN isotopologue whose line list has been downloaded.
        nu_range : tuple of float or None, optional
            Wavenumber selection: only the records with ``numin <= nu <= numax`` are
            copied (unchanged), to files named with the range
            (:meth:`~astrolinedata.backends.base.Backend.output_paths`).
        smin : float or None, optional
            Intensity cutoff: only the records with ``sw >= smin`` are copied
            (S at 296 K including the natural abundance, as HITRAN gives it); the file
            names get the cutoff too.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the line list is not in the cache.
        ValueError
            If a line of the ``.par`` is not 160 characters long, no line is selected,
            or the partition function has no values on the configured grid.
        """
        raw = self._lines_path(iso)
        info_path = raw.with_suffix(".json")
        if not raw.is_file():
            raise FileNotFoundError(f"no cached HITRAN lines for {iso.iso_slug}; download first")
        dl = json.loads(info_path.read_text(encoding="utf-8")) if info_path.is_file() else {}

        paths = self.output_paths(iso, nu_range, smin)
        existing = self._existing_outputs(paths)
        paths["par"].parent.mkdir(parents=True, exist_ok=True)
        if nu_range is None and smin is None:
            shutil.copyfile(raw, paths["par"])
        elif filter_par(raw, paths["par"], *(nu_range or (0.0, math.inf)), smin=smin) == 0:
            paths["par"].unlink()
            raise ValueError(f"HITRAN has no {iso.iso_slug} lines {describe_selection(nu_range, smin)}")
        check = check_par(paths["par"])
        if not check.ok:
            raise ValueError(f"{paths['par']}: {check.n_bad} lines are not 160 characters long")

        temps, q, pf_info = self.partition_function(iso)
        if not temps:
            raise ValueError(f"no partition-function values for {iso.iso_slug} on the configured grid")
        write_pf(paths["pf"], temps, q)

        meta = base_metadata(iso)
        meta.update(
            {
                "abundance_scaled": True,
                "n_lines": check.n_lines,
                "wl_min": check.wl_min,
                "wl_max": check.wl_max,
                "nu_range": nu_range_metadata(nu_range),
                "smin": smin,
                "q296": iso.extra.get("q296"),
                "line_list": {
                    "source": "HITRAN line-by-line API, native 160-character records (unchanged)",
                    "nu_min": NU_MIN,
                    "nu_max": NU_MAX,
                    "intensity_reference_temperature": 296.0,
                },
                "partition_function": {
                    **pf_info,
                    "tmin": temps[0],
                    "tmax": temps[-1],
                    "tstep": self.config.pf_tstep,
                    "n": len(temps),
                },
                "download": {k: dl.get(k) for k in ("date", "url", "bytes")},
                "references": [reference("Gordon2026"), reference("Gamache2025")]
                + ([reference("Kochanov2016")] if pf_info["source"].startswith("HAPI") else []),
            }
        )
        json_path = self._write_outputs(paths, meta, temps, q, existing)
        logger.info("HITRAN %s: wrote %s (%s)", iso.iso_slug, json_path.with_suffix(""), meta["output_format"])
        return json_path

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Report HITRAN changes since the local data was downloaded.

        Reads the HITRAN home page (no cache) and reports:

        * a newer edition: if the newest ``HITRANyyyy`` named on the page is newer than
          the dataset of local files, one item listing these files;
        * news: every entry of the "Database Updates" panel dated in or after the month
          in which any local file was downloaded (download date, else creation date
          of the metadata). ``species`` lists the local files whose molecule the entry
          seems to mention (:func:`mentions_molecule`, best effort; may be empty);
        * a warning item if the panel cannot be found (the layout may have changed);
        * a single warning item if the home page cannot be fetched.

        Line data is never downloaded for the check.

        Returns
        -------
        list of UpdateInfo
            The items described above; empty if there is no local HITRAN data (then
            the page is not fetched).
        """
        local = self.local_metadata()
        if not local:
            return []
        try:
            text = get_text(HOME_URL)
        except DownloadError as exc:
            # reported like the ExoMol backend does, instead of raising
            return [UpdateInfo(database=self.name, title="Could not read hitran.org", details=str(exc))]
        reports: list[UpdateInfo] = []

        editions = parse_editions(text)
        if editions:
            current = f"HITRAN{editions[-1]}"
            older = [m["isotopologue"] + "__" + m["dataset"] for _, m in local if m.get("dataset", "") < current]
            if older:
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"New HITRAN edition {current} available",
                        species=older,
                        remote_version=current,
                    )
                )

        news = parse_news(text)
        if not news:
            reports.append(
                UpdateInfo(
                    database=self.name,
                    title="Could not read the 'Database Updates' panel on hitran.org",
                    details="The page layout may have changed; please check https://hitran.org/ manually.",
                )
            )
            return reports

        for entry in news:
            when = (entry["year"], entry["month"])
            affected = []
            for _, meta in local:
                date = (meta.get("download") or {}).get("date") or meta.get("created", "")
                try:
                    downloaded = datetime.fromisoformat(date)
                except ValueError:
                    continue
                if when >= (downloaded.year, downloaded.month):
                    affected.append(meta)
            if not affected:
                continue
            text_all = f"{entry['title']} {entry['details']}"
            matched = [
                f"{m['isotopologue']}__{m['dataset']}"
                for m in affected
                if mentions_molecule(text_all, m["molecule"])
            ]
            reports.append(
                UpdateInfo(
                    database=self.name,
                    title=entry["title"],
                    date=f"{entry['year']}-{entry['month']:02d}",
                    details=entry["details"],
                    species=matched,
                )
            )
        return reports


# ---------------------------------------------------------------------------- helpers
class _FatalDownloadError(DownloadError):
    """Download error that a retry will not fix (404, 403)."""


def _http_download(url: str, dest: Path) -> tuple[int, int | None]:
    """Stream ``url`` to ``dest``. Returns (bytes received, Content-Length or None).

    requests asks for gzip, so HITRAN sends the data compressed in chunks (complete
    or an error). Without compression the server announces a Content-Length that
    counts two bytes per line ending; a stream that ends early is then caught by
    the validation in :func:`_validate_lines`. (urllib was seen to truncate
    downloads silently.)
    """
    received = 0
    claimed = None
    try:
        with requests.get(url, stream=True, timeout=TIMEOUT, headers={"User-Agent": USER_AGENT}) as resp:
            if resp.status_code == 404:
                raise _FatalDownloadError(f"HITRAN has no line data for this request ({url})")
            if resp.status_code == 403:
                raise _FatalDownloadError("HITRAN refused the request (daily API limit exceeded?)")
            resp.raise_for_status()
            if not resp.headers.get("Content-Encoding"):
                length = resp.headers.get("Content-Length", "")
                claimed = int(length) if length.isdigit() else None
            with open(dest, "wb") as fh:
                try:
                    for chunk in resp.iter_content(1 << 16):
                        fh.write(chunk)
                        received += len(chunk)
                except (requests.exceptions.ChunkedEncodingError, requests.exceptions.ConnectionError):
                    if claimed is None:
                        raise
                    # identity encoding: the announced length is too large by design;
                    # completeness is decided by _validate_lines
    except requests.RequestException as exc:
        raise DownloadError(f"HITRAN download failed: {exc}") from exc
    return received, claimed


def _validate_lines(path: Path, iso: Isotopologue, received: int, claimed: int | None) -> int:
    """Check a downloaded HITRAN line list; returns the number of lines.

    Raises :class:`~astrolinedata.net.DownloadError` for wrong line lengths or ids, no
    lines, or a size that does not match ``claimed``.
    """
    expected_prefix = f"{iso.mol_id:2d}{iso_code(iso.local_iso_id)}"
    n = 0
    with open(path, encoding="ascii", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if len(line) != PAR_LINE_LENGTH:
                raise DownloadError(f"HITRAN download: line {i} has {len(line)} characters, expected 160")
            if line[:3] != expected_prefix:
                raise DownloadError(
                    f"HITRAN download: line {i} belongs to {line[:3]!r}, expected {expected_prefix!r}"
                )
            n += 1
    if n == 0:
        raise DownloadError(f"HITRAN returned no lines for {iso.iso_slug}")
    # The server's Content-Length counts two bytes per line ending but sends one.
    if claimed is not None and claimed not in (received, received + n):
        raise DownloadError(
            f"HITRAN download incomplete: received {received} bytes, server announced {claimed}"
        )
    return n
