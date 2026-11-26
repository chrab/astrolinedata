"""LAMDA backend (Leiden Atomic and Molecular Database).

LAMDA (https://home.strw.leidenuniv.nl/~moldata/) has no API and no machine-readable
index:

* ``index.html`` links one page per molecule (``CO.html``, ...), and these link the
  datafiles ``datafiles/<file>.dat``. Only linked files are current; older files can stay
  on the server.
* LAMDA's file names do not say reliably which isotopologue, spin isomer and variant a
  file holds. A curated table shipped with the package (``lamda_species.json``,
  :func:`load_lamda_table`) maps each file to molecule, iso slug and spin isomer; files
  not in the table are listed by file name (molecule = their LAMDA page).
* There are no version numbers. Versions are the HTTP ``Last-Modified`` dates (and
  ``ETag``) of the files; changes are described in ``database.history`` (dated text).

Data flow:

* Catalogue: the table, plus the index and molecule pages (each cached for
  :data:`CATALOGUE_MAX_AGE_DAYS`) to tell current files from superseded ones and to
  find new files. Without network access the table alone is used.
* Download: ``GET datafiles/<file>`` into ``<cache>/lamda/datafiles/<file>``, with
  ``<file>.json`` (URL, date, Last-Modified, ETag).
* Conversion: ``pylamda.read`` (partners by LAMDA ID)
  and the common NLTE writer (:class:`~astrolinedata.backends.nlte.NlteBackend`).
* Updates: Last-Modified/ETag per local file (HEAD request); for a changed file, the new
  version is compared with the local data (``pylamda.compare``);
  files no longer linked; new files on the page of a local molecule; and the
  ``database.history`` entries since the download that name a local molecule or file.

Design: ``docs/design_nlte.md``.
"""

from __future__ import annotations

import html as htmllib
import json
import re
import tempfile
from dataclasses import dataclass, replace
from datetime import date, datetime, timezone
from email.utils import parsedate_to_datetime
from importlib import resources
from pathlib import Path

import requests

from pylamda import compare as compare_lamda
from pylamda import read as read_lamda

from ..log import logger
from ..metadata import now_iso
from ..net import TIMEOUT, USER_AGENT, DownloadError, cached_text, get_text, polite_download
from ..species import Isotopologue, molecule_matches, molecule_matches_casefold
from .base import DatasetChoiceError, NotFoundError, NuRange, UpdateInfo
from .nlte import (
    DatasetOption,
    NlteBackend,
    format_options,
    is_main_slug,
    isomer_matches,
    log_issues,
    parse_spin_isomer,
    split_spin_isomer,
)

#: LAMDA home page (index of the molecule pages).
BASE_URL = "https://home.strw.leidenuniv.nl/~moldata/"
#: Directory of the datafiles.
DATAFILE_URL = BASE_URL + "datafiles/"
#: Revision history (dated text lines).
HISTORY_URL = BASE_URL + "database.history"
#: Maximum age [days] of the cached index and molecule pages.
CATALOGUE_MAX_AGE_DAYS = 7.0
#: Pages linked from the index that are not molecule pages.
_NOT_MOLECULE_PAGES = {"fredrik", "molformat", "radex"}


def load_lamda_table() -> list[dict]:
    """The curated table of LAMDA files shipped with the package.

    Returns
    -------
    list of dict
        One entry per file: ``file``, ``page`` (LAMDA molecule page), ``molecule``,
        ``iso_slug``, ``spin_isomer`` (or None), ``variant``, ``label`` (link text on
        the page) and ``comment`` (assumptions made, see ``docs/design_nlte.md``).
    """
    text = resources.files("astrolinedata.backends").joinpath("lamda_species.json").read_text(encoding="utf-8")
    return json.loads(text)["files"]


def parse_index(text: str) -> list[str]:
    """Molecule page names linked from the LAMDA index page.

    Parameters
    ----------
    text : str
        HTML of the index page.

    Returns
    -------
    list of str
        Page names without ``.html`` (``CO``, ``H2O``, ``H2D+``, ...), in page order,
        each once; links to pages that are not molecule pages are left out.
    """
    # quotes are optional: the index has e.g. <a href=CCH.html> (C2H), C2S, CH2
    pages = re.findall(r'href\s*=\s*["\']?([^"\'\s<>/:#?]+)\.html(?=["\'\s>])', text, flags=re.I)
    return list(dict.fromkeys(p for p in pages if p.lower() not in _NOT_MOLECULE_PAGES))


def parse_page(text: str) -> dict[str, str]:
    """Datafiles linked from a LAMDA molecule page.

    Parameters
    ----------
    text : str
        HTML of the molecule page.

    Returns
    -------
    dict of str to str
        File name (``oh2o@daniel.dat``) -> link text without HTML tags, in page order.
    """
    out: dict[str, str] = {}
    for href, label in re.findall(r'<a[^>]+href=["\'][^"\']*datafiles/([^"\'/]+\.dat)["\'][^>]*>(.*?)</a>',
                                  text, flags=re.S | re.I):
        out.setdefault(href, re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", "", label))).strip())
    return out


@dataclass
class HistoryEntry:
    """One entry of LAMDA's ``database.history``.

    Attributes
    ----------
    date : datetime.date
        Date of the entry.
    text : str
        The entry text (continuation lines joined; editor initials included).
    """

    date: date
    text: str


_HISTORY_LINE = re.compile(r"^(\d{1,2})([a-z]{3})(\d{4})\s+(.*)$", re.I)
_MONTHS = {m: i for i, m in enumerate(("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct",
                                         "nov", "dec"), 1)}


def parse_history(text: str) -> list[HistoryEntry]:
    """Entries of LAMDA's ``database.history``.

    Parameters
    ----------
    text : str
        The history file: dated lines (``17feb2005   FLS   text``), each followed by
        indented continuation lines.

    Returns
    -------
    list of HistoryEntry
        The entries in file order; lines with an invalid date are skipped.
    """
    entries: list[HistoryEntry] = []
    for line in text.splitlines():
        m = _HISTORY_LINE.match(line)
        if m and m.group(2).lower() in _MONTHS:
            try:
                day = date(int(m.group(3)), _MONTHS[m.group(2).lower()], int(m.group(1)))
            except ValueError:
                continue
            entries.append(HistoryEntry(day, m.group(4).strip()))
        elif entries and line[:1].isspace() and line.strip() and not set(line.strip()) <= {".", "=", "-"}:
            entries[-1].text += " " + line.strip()
    return entries


def mentions(text: str, names: list[str]) -> bool:
    """Whether a text names one of some molecules or files as a word.

    Parameters
    ----------
    text : str
        The text (e.g. a history entry).
    names : list of str
        Names to look for (molecule, page, file name); empty names are ignored.

    Returns
    -------
    bool
        True if a name occurs not preceded or followed by a word character or ``+``
        (``OH`` does not match ``OH+``).
    """
    for name in names:
        if name and re.search(rf"(?<![\w+]){re.escape(name)}(?![\w+])", text):
            return True
    return False


def _http_date(value: str | None) -> str | None:
    """HTTP date (``Fri, 08 Feb 2013 09:24:38 GMT``) as ISO 8601 UTC, or None."""
    if not value:
        return None
    try:
        return parsedate_to_datetime(value).astimezone(timezone.utc).isoformat(timespec="seconds")
    except (TypeError, ValueError):
        return None


class LamdaBackend(NlteBackend):
    """Backend for the Leiden Atomic and Molecular Database (LAMDA).

    Parameters
    ----------
    config : Config
        Configuration; this backend uses the directories.

    Attributes
    ----------
    name : str
        ``"lamda"``.
    """

    name = "lamda"
    database_references = ("Schoier2005", "vanderTak2020")

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None
        self._all: list[Isotopologue] = []

    # ------------------------------------------------------------ catalogue
    def _entry(self, row: dict) -> Isotopologue:
        stem = row["file"][: -len(".dat")] if row["file"].endswith(".dat") else row["file"]
        return Isotopologue(
            database=self.name,
            molecule=row.get("molecule") or row["page"],
            iso_slug=row.get("iso_slug") or "",
            dataset=stem,
            spin_isomer=row.get("spin_isomer"),
            extra={k: row.get(k, "") for k in ("file", "page", "variant", "label", "comment")},
        )

    def linked_files(self, refresh: bool = False, fallback: bool = True) -> dict[str, dict[str, str]]:
        """Datafiles linked from the LAMDA molecule pages: ``{page: {file: label}}``.

        The index and every molecule page are cached for :data:`CATALOGUE_MAX_AGE_DAYS`
        (about 60 small pages on the first call).

        Parameters
        ----------
        refresh : bool, optional
            Read the pages again even if the cached copies are recent.
        fallback : bool, optional
            Use cached copies of pages that cannot be read, and skip unreadable
            molecule pages with a warning (default). False raises instead (update check).

        Returns
        -------
        dict of str to dict of str to str
            Per molecule page, the linked file names and their link texts.

        Raises
        ------
        DownloadError
            If the index cannot be fetched and is not cached; with ``fallback=False``,
            if any page cannot be fetched.
        """
        web = self.cache_dir / "web"
        index = cached_text(BASE_URL, web / "index.html", CATALOGUE_MAX_AGE_DAYS, refresh, fallback)
        out: dict[str, dict[str, str]] = {}
        for page in parse_index(index):
            try:
                text = cached_text(f"{BASE_URL}{page}.html", web / f"{page}.html", CATALOGUE_MAX_AGE_DAYS, refresh,
                                   fallback)
            except DownloadError as exc:
                if not fallback:
                    raise
                logger.warning("LAMDA page %s not readable: %s", page, exc)
                continue
            out[page] = parse_page(text)
        return out

    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        """The current LAMDA datafiles, one :class:`Isotopologue` per file.

        Built from the curated table (:func:`load_lamda_table`) and the molecule pages
        (:meth:`linked_files`): files in the table that their page no longer links are
        left out (they stay available by explicit dataset name), linked files that are
        not in the table are added with molecule = page name and no iso slug. Without
        network access the table alone is used (with a warning).

        Parameters
        ----------
        refresh : bool, optional
            Read the index and molecule pages again even if the cached copies are
            recent.

        Returns
        -------
        list of Isotopologue
            ``dataset`` = file name without ``.dat``; ``extra`` holds ``file``, ``page``,
            ``variant``, ``label``, ``comment`` (and ``unmapped`` for files not in the
            table).
        """
        if self._catalogue is not None and not refresh:
            return self._catalogue
        table = load_lamda_table()
        entries = [self._entry(row) for row in table]
        try:
            linked = self.linked_files(refresh)
        except DownloadError as exc:
            logger.warning("LAMDA index not readable (%s); using the file table of astrolinedata only", exc)
            linked = {}
        current = []
        for e in entries:
            files = linked.get(e.extra["page"])
            if files is not None and e.extra["file"] not in files:
                logger.debug("LAMDA %s: no longer linked from %s.html", e.extra["file"], e.extra["page"])
                continue
            current.append(e)
        known = {row["file"] for row in table}
        for page, files in linked.items():
            for file, label in files.items():
                if file not in known:
                    logger.info("LAMDA file %s (page %s) is not in astrolinedata's table; listed without iso slug",
                                file, page)
                    current.append(self._entry({"file": file, "page": page, "label": label}))
                    current[-1].extra["unmapped"] = True
        self._all = entries + [e for e in current if e.extra.get("unmapped")]
        self._catalogue = current
        return current

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Current datafiles of a molecule.

        Parameters
        ----------
        molecule : str or None, optional
            Molecule (``"H3+"``) or LAMDA page name (``"H2D+"``); exact case first,
            then case-insensitive. None lists all datafiles.
        refresh : bool, optional
            Passed to :meth:`catalogue`.

        Returns
        -------
        list of Isotopologue
            Matching catalogue entries; empty if the molecule is unknown.
        """
        entries = self.catalogue(refresh)
        if molecule is None:
            return entries
        for match in (molecule_matches, molecule_matches_casefold):
            hits = [e for e in entries if match(molecule, e.molecule) or match(molecule, e.extra.get("page", ""))]
            if hits:
                return hits
        return []

    def find(self, molecule, isotopologue=None, dataset=None, spin_isomer=None) -> Isotopologue:
        """Select one LAMDA datafile.

        Parameters
        ----------
        molecule : str
            Molecule formula (``"H2O"``) or LAMDA page name (``"H2D+"``).
        isotopologue : str or None, optional
            Iso slug, optionally with the spin isomer as prefix (``"ortho-1H2-16O"``,
            ``"p-1H2-16O"``). Default: the main isotopologue.
        dataset : str or None, optional
            File name with or without ``.dat`` (``"oh2o@daniel"``); also files no
            longer linked from their page. Default: the only file that matches.
        spin_isomer : str or None, optional
            ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"`` (or ``o``, ``p``, ...),
            or ``"none"``: only datasets without spin isomer. Default: any.

        Returns
        -------
        Isotopologue
            The catalogue entry of the file.

        Raises
        ------
        NotFoundError
            If nothing matches or the spin isomer is unknown.
        DatasetChoiceError
            If several files match and no dataset is given; the options list them.
        """
        slug, prefix_isomer = split_spin_isomer(isotopologue)
        isomer = prefix_isomer or parse_spin_isomer(spin_isomer)
        entries = self.list_species(molecule)
        if dataset is not None:
            key = str(dataset).strip()
            key = key[:-4] if key.lower().endswith(".dat") else key
            pool = entries + [e for e in self._all if e not in entries and
                              (molecule_matches_casefold(molecule, e.molecule)
                               or molecule_matches_casefold(molecule, e.extra.get("page", "")))]
            hits = [e for e in pool if e.dataset.casefold() == key.casefold()]
            hits = [e for e in hits if (slug is None or e.iso_slug.casefold() == slug.casefold())
                    and isomer_matches(e.spin_isomer, isomer)]
            if not hits:
                raise NotFoundError(
                    f"LAMDA has no datafile {dataset!r} for {molecule}"
                    + (f" {isotopologue}" if isotopologue else "")
                    + (f". Datafiles:\n{format_options(self._options(entries))}" if entries else "")
                )
            return hits[0]
        if not entries:
            raise NotFoundError(
                f"LAMDA has no molecule {molecule!r}; molecules: {', '.join(self.molecules())}"
            )
        if slug is None:
            mains = [e for e in entries if is_main_slug(e.iso_slug)]
            slug_pick = (mains or entries)[0].iso_slug
            cands = [e for e in entries if e.iso_slug == slug_pick]
        else:
            cands = [e for e in entries if e.iso_slug == slug] or [
                e for e in entries if e.iso_slug.casefold() == slug.casefold()
            ]
            if not cands:
                raise NotFoundError(
                    f"LAMDA has no {slug} for {molecule}. Datafiles:\n{format_options(self._options(entries))}"
                )
        if isomer is not None:
            cands = [e for e in cands if isomer_matches(e.spin_isomer, isomer)]
            if not cands:
                raise NotFoundError(f"LAMDA has no {isomer or 'non-isomer'} {slug or molecule} datafile")
        if len(cands) == 1:
            return cands[0]
        options = self._options(cands)
        raise DatasetChoiceError(
            f"LAMDA has several datafiles for {cands[0].iso_slug or molecule}:\n{format_options(options)}\n"
            f"Choose one with --dataset NAME (Python: dataset=\"NAME\"), or all with --dataset all.",
            options,
        )

    @staticmethod
    def _options(entries: list[Isotopologue]) -> list[DatasetOption]:
        out = []
        for e in entries:
            parts = [f"{e.spin_isomer}-{e.iso_slug}" if e.spin_isomer else (e.iso_slug or "(not mapped)")]
            if e.extra.get("variant"):
                parts.append(e.extra["variant"])
            if e.extra.get("label"):
                parts.append(f"LAMDA: {e.extra['label']}")
            out.append(DatasetOption(e.dataset, "; ".join(parts)))
        return out

    # ------------------------------------------------------------ download
    def _raw_path(self, iso: Isotopologue) -> Path:
        return self.cache_dir / "datafiles" / iso.extra.get("file", f"{iso.dataset}.dat")

    def download(self, iso: Isotopologue, force: bool = False, nu_range: NuRange | None = None) -> None:
        """Download the datafile into ``<cache>/lamda/datafiles/`` (skipped if cached).

        Writes ``<file>`` and ``<file>.json`` (``url``, ``date``, ``last_modified``,
        ``etag``, ``bytes``).

        Parameters
        ----------
        iso : Isotopologue
            The datafile (from :meth:`find`).
        force : bool, optional
            Download again even if the file is cached.
        nu_range : None
            Not available for NLTE data.

        Raises
        ------
        DownloadError
            If the file cannot be fetched.
        ValueError
            If ``nu_range`` is given (not available for NLTE data).
        """
        self._no_selection(nu_range, None)
        raw = self._raw_path(iso)
        if raw.is_file() and raw.with_name(raw.name + ".json").is_file() and not force:
            logger.info("LAMDA %s: using cached %s", iso.name, raw)
            return
        url = DATAFILE_URL + raw.name
        logger.info("LAMDA %s: downloading %s", iso.name, url)
        try:
            with polite_download(url, self.config.download_delay):
                resp = requests.get(url, timeout=TIMEOUT, headers={"User-Agent": USER_AGENT})
            resp.raise_for_status()
        except requests.RequestException as exc:
            raise DownloadError(f"cannot fetch {url}: {exc}") from exc
        raw.parent.mkdir(parents=True, exist_ok=True)
        part = raw.with_name(raw.name + ".part")
        part.write_bytes(resp.content)
        part.replace(raw)
        info = {
            "url": url,
            "date": now_iso(),
            "last_modified": _http_date(resp.headers.get("Last-Modified")),
            "etag": resp.headers.get("ETag"),
            "bytes": len(resp.content),
        }
        raw.with_name(raw.name + ".json").write_text(json.dumps(info, indent=1), encoding="utf-8")

    def convert(self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None) -> Path:
        """Write the normalised ``.dat``, ``.json`` and ``.kv`` of a downloaded datafile.

        The file is read with collision partners identified by their LAMDA ID; the
        version is the file's ``Last-Modified`` date.

        Parameters
        ----------
        iso : Isotopologue
            The datafile (from :meth:`find`).
        nu_range, smin : None
            Not available for NLTE data.

        Returns
        -------
        pathlib.Path
            Path of the ``.json`` metadata file.

        Raises
        ------
        FileNotFoundError
            If the datafile is not in the cache.
        ValueError
            If a selection is given, or the file cannot be read.
        """
        self._no_selection(nu_range, smin)
        raw = self._raw_path(iso)
        if not raw.is_file():
            raise FileNotFoundError(f"LAMDA datafile {raw.name} not in the cache; download first")
        info_path = raw.with_name(raw.name + ".json")
        info = json.loads(info_path.read_text(encoding="utf-8")) if info_path.is_file() else {}
        data = read_lamda(raw)  # partners by ID, as the format says
        log_issues(raw.name, data)
        version = (info.get("last_modified") or "")[:10] or None
        data.source = (f"LAMDA {info.get('url', DATAFILE_URL + raw.name)}"
                       + (f" (Last-Modified {info['last_modified']})" if info.get("last_modified") else "")
                       + (f", retrieved {info['date'][:10]}" if info.get("date") else ""))
        iso = replace(iso, version=version)
        extra = {
            "download": {"date": info.get("date"), "url": info.get("url"),
                         "last_modified": info.get("last_modified"), "etag": info.get("etag")},
            "lamda": {k: iso.extra.get(k) or None for k in ("file", "page", "variant", "label", "comment")},
        }
        return self._write_nlte(iso, data, extra)

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        """Report LAMDA changes since the local data was downloaded.

        Per local datafile: a changed ``Last-Modified``/``ETag`` (HEAD request; the new
        file is then downloaded to a temporary file and compared with the local data,
        the summary goes into ``details``), a file no longer linked from its page, and
        new files on its page. Then the ``database.history`` entries dated after the
        earliest download that name a local molecule, page or file. Empty if there is
        no local LAMDA data (nothing is fetched).

        Returns
        -------
        list of UpdateInfo
            One report per finding; pages, files or the history that cannot be read
            are reported as "Could not ..." (never compared with cached copies).
        """
        local = self.local_metadata()
        if not local:
            return []
        reports: list[UpdateInfo] = []
        try:
            linked = self.linked_files(refresh=True, fallback=False)
        except DownloadError as exc:
            linked = {}
            reports.append(UpdateInfo(database=self.name, title="Could not read the LAMDA pages", details=str(exc)))
        known_files = {row["file"] for row in load_lamda_table()}
        local_files: dict[str, str] = {}
        for json_path, meta in local:
            lamda = meta.get("lamda") or {}
            file, page = lamda.get("file"), lamda.get("page")
            name = json_path.stem
            if not file:
                continue
            local_files[file] = page
            dl = meta.get("download") or {}
            url = DATAFILE_URL + file
            try:
                head = requests.head(url, timeout=TIMEOUT, headers={"User-Agent": USER_AGENT}, allow_redirects=True)
                head.raise_for_status()
            except requests.RequestException as exc:
                reports.append(UpdateInfo(database=self.name, title=f"Could not check {file}", details=str(exc),
                                          species=[name]))
                continue
            remote_lm = _http_date(head.headers.get("Last-Modified"))
            remote_etag = head.headers.get("ETag")
            changed = (remote_lm and remote_lm != dl.get("last_modified")) or (
                remote_etag and dl.get("etag") and remote_etag != dl["etag"])
            if changed:
                reports.append(UpdateInfo(
                    database=self.name,
                    title=f"LAMDA datafile {file} changed",
                    date=(remote_lm or "")[:10] or None,
                    details=self._diff_text(json_path.with_suffix(".dat"), url),
                    species=[name],
                    local_version=meta.get("database_version"),
                    remote_version=(remote_lm or "")[:10] or None,
                ))
            files = linked.get(page)
            if files is not None and file not in files:
                reports.append(UpdateInfo(
                    database=self.name,
                    title=f"LAMDA datafile {file} is no longer linked from {page}.html (superseded?)",
                    details="datafiles linked now: " + ", ".join(files),
                    species=[name],
                ))
        for page in sorted({p for p in local_files.values() if p}):
            new = [f for f in linked.get(page, {}) if f not in known_files and f not in local_files]
            if new:
                reports.append(UpdateInfo(database=self.name, title=f"New LAMDA datafiles on {page}.html",
                                          details=", ".join(new)))
        reports += self._history_reports(local)
        return reports

    def _diff_text(self, local_dat: Path, url: str) -> str:
        """Summary of the differences between the local data and the remote file at ``url``."""
        try:
            text = get_text(url)
        except DownloadError as exc:
            return f"new version not readable: {exc}"
        with tempfile.TemporaryDirectory() as tmp:
            new = Path(tmp) / "new.dat"
            new.write_text(text, encoding="utf-8")
            try:
                diff = compare_lamda(read_lamda(local_dat), read_lamda(new))
            except (OSError, ValueError) as exc:
                return f"could not compare with the local data: {exc}"
        return "\n".join(diff.summary()) or "no change in the data (only the file was rewritten)"

    def _history_reports(self, local: list[tuple[Path, dict]]) -> list[UpdateInfo]:
        """History entries after the download of a local file that name its molecule,
        LAMDA page or file (e.g. ``H3+``, ``H2D+``, ``o-h2d+.dat``)."""
        try:
            entries = parse_history(get_text(HISTORY_URL))
        except DownloadError as exc:
            return [UpdateInfo(database=self.name, title="Could not read the LAMDA history", details=str(exc))]
        out = []
        for entry in entries:
            species = []
            for json_path, meta in local:
                lamda = meta.get("lamda") or {}
                downloaded = (meta.get("download") or {}).get("date")
                if downloaded and entry.date <= datetime.fromisoformat(downloaded).date():
                    continue
                names = [meta.get("molecule", ""), lamda.get("page") or "", lamda.get("file") or ""]
                if mentions(entry.text, names):
                    species.append(json_path.stem)
            if species:
                out.append(UpdateInfo(database=self.name, title=f"LAMDA history: {entry.text[:100]}",
                                      date=entry.date.isoformat(), details=entry.text, species=species))
        return out
