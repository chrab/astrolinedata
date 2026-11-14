"""HITRAN backend.

* Catalogue: the iso-meta page https://hitran.org/docs/iso-meta/ (cached 30 days).
* Line lists: the HITRAN line-by-line API (``/lbl/api``), which returns the native
  160-character records. They are stored unchanged (intensities include the natural
  isotopic abundance, as in HITRAN). No API key is needed for this endpoint.
* Partition functions: HAPI ``partitionSum`` (TIPS_2025, default) or the HITRAN
  ``q<N>.txt`` files, on the configured grid cut to the native TIPS range
  (HAPI does not extrapolate).
* Updates: HITRAN edition and the "Database Updates" panel on the home page.
"""

from __future__ import annotations

import html as htmllib
import importlib
import json
import re
import shutil
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

import numpy as np
import requests

from ..formats.par import PAR_LINE_LENGTH, check_par, iso_code
from ..formats.pf import write_pf
from ..log import logger, quiet_import
from ..metadata import base_metadata, now_iso, write_kv, write_metadata
from ..net import TIMEOUT, USER_AGENT, DownloadError, cached_text, get_text
from ..references import reference
from ..species import Isotopologue, html_to_text, hitran_formula_to_slug, molecule_dirname
from .base import Backend, NotFoundError, UpdateInfo

EDITION = "HITRAN2024"
HOME_URL = "https://hitran.org/"
ISO_META_URL = "https://hitran.org/docs/iso-meta/"
LBL_URL = "https://hitran.org/lbl/api"
Q_URL = "https://hitran.org/data/Q/q{gid}.txt"
NU_MIN, NU_MAX = 0.0, 1.0e6
CATALOGUE_MAX_AGE_DAYS = 30.0
DOWNLOAD_ATTEMPTS = 3

# Common names used to recognise molecules in the free-text "Database Updates" panel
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
    """Parse '9.97317&nbsp;&times;&nbsp;10<sup>-1</sup>' or plain numbers."""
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
    """Parse the HITRAN iso-meta page into isotopologue records."""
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
    """All HITRAN edition names (HITRANyyyy) mentioned on a page, sorted."""
    return sorted(set(re.findall(r"HITRAN(\d{4})", text)))


def parse_news(text: str) -> list[dict]:
    """Entries of the "Database Updates" panel on the HITRAN home page.

    Returns dicts with ``year``, ``month``, ``title`` and ``details``. Only the
    section after the "Database Updates" heading is used (the page has a general
    news panel with the same markup); an empty list means the panel was not found.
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
    """Best-effort check whether a free-text update entry concerns ``molecule``."""
    if re.search(rf"(?<![A-Za-z0-9]){re.escape(molecule)}(?![A-Za-z0-9])", text):
        return True
    lower = text.lower()
    return any(name in lower for name in COMMON_NAMES.get(molecule, ()))


# ---------------------------------------------------------------------------- backend
class HitranBackend(Backend):
    name = "hitran"

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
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
        if molecule is not None and molecule.strip().isdigit():
            mol_id = int(molecule)
            return [e for e in self.catalogue(refresh) if e.mol_id == mol_id]
        return super().list_species(molecule, refresh)

    def find(self, molecule, isotopologue=None, dataset=None) -> Isotopologue:
        if dataset not in (None, EDITION):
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
        return self.cache_dir / "lines" / f"{iso.global_id}.par"

    def download(self, iso: Isotopologue, force: bool = False) -> None:
        dest = self._lines_path(iso)
        info_path = dest.with_suffix(".json")
        if dest.is_file() and info_path.is_file() and not force:
            logger.info("HITRAN %s: using cached lines %s", iso.iso_slug, dest)
            return
        url = f"{LBL_URL}?iso_ids_list={iso.global_id}&numin={NU_MIN:.0f}&numax={NU_MAX:.0f}"
        logger.info("HITRAN %s: downloading lines ...", iso.iso_slug)
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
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
                logger.warning("HITRAN %s: %s; retrying (%d/%d)", iso.iso_slug, exc, attempt + 1, DOWNLOAD_ATTEMPTS)
        tmp.replace(dest)
        info = {"url": url, "date": now_iso(), "bytes": received, "n_lines": n_lines}
        info_path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        logger.info("HITRAN %s: %d lines", iso.iso_slug, n_lines)

    # ------------------------------------------------------------ partition function
    def partition_function(self, iso: Isotopologue) -> tuple[list[float], list[float], dict]:
        """Q(T) on the configured grid, cut to the native range. Returns (T, Q, info)."""
        grid = self.config.pf_grid()
        if self.config.hitran_q_source == "hapi":
            try:
                return self._pf_hapi(iso, grid)
            except NotFoundError as exc:
                logger.warning("%s; falling back to the HITRAN q-file", exc)
        return self._pf_qfile(iso, grid)

    def _pf_hapi(self, iso, grid):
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
        url = iso.extra.get("q_url") or Q_URL.format(gid=iso.global_id)
        text = cached_text(url, self.cache_dir / "q" / f"q{iso.global_id}.txt", CATALOGUE_MAX_AGE_DAYS)
        rows = [line.split() for line in text.splitlines() if line.strip()]
        data = np.array([[float(r[0]), float(r[1])] for r in rows if len(r) >= 2])
        tmin, tmax = float(data[0, 0]), float(data[-1, 0])
        temps = [t for t in grid if tmin <= t <= tmax]
        q = [float(v) for v in np.interp(temps, data[:, 0], data[:, 1])]
        info = {"source": "HITRAN q-file", "url": url, "native_tmin": tmin, "native_tmax": tmax}
        return temps, q, info

    # ------------------------------------------------------------ convert
    def convert(self, iso: Isotopologue) -> Path:
        raw = self._lines_path(iso)
        info_path = raw.with_suffix(".json")
        if not raw.is_file():
            raise FileNotFoundError(f"no cached HITRAN lines for {iso.iso_slug}; download first")
        dl = json.loads(info_path.read_text(encoding="utf-8")) if info_path.is_file() else {}

        paths = self.output_paths(iso)
        paths["par"].parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(raw, paths["par"])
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
                "q296": iso.extra.get("q296"),
                "files": {ext: p.name for ext, p in paths.items()},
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
        write_metadata(paths["json"], meta)
        write_kv(paths["kv"], meta)
        logger.info("HITRAN %s: wrote %s", iso.iso_slug, paths["par"])
        return paths["json"]

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        local = self.local_metadata()
        if not local:
            return []
        text = get_text(HOME_URL)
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
    """Check a downloaded HITRAN line list; returns the number of lines."""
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
