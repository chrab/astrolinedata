"""ExoMol backend.

ExoMol data is downloaded and converted with PyExoCross, the ExoMol conversion
tool, and its output is used as is (intensities without abundance scaling,
partition functions computed from the states file, broadening defaults and
quantum-number fields as PyExoCross writes them). This module only calls
PyExoCross, moves/renames the output, adds the line-count header to the .pf file
and writes the metadata.

* Catalogue: the ExoMol master file https://www.exomol.com/db/exomol.all
  (lists the recommended dataset of each isotopologue; cached 7 days).
* Datasets: the ExoMol API https://exomol.com/api/?molecule=<M>&datatype=linelist
  lists all line-list datasets of a molecule with a ``recommended`` flag (the same
  API PyExoCross uses to pick the recommended dataset; cached 7 days). Used for
  isotopologues that are not in exomol.all and to check explicit dataset names.
* Raw cache: ``<cache>/exomol/<molecule>/<iso_slug>/<dataset>/`` (same layout as
  exomol.com).
* Updates: the dataset version in the remote ``.def.json`` compared with the
  local one, plus changes of the recommended dataset in exomol.all.
"""

from __future__ import annotations

import json
import shutil
import warnings
from dataclasses import dataclass, replace
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

from ..formats.par import check_par
from ..formats.pf import add_count_header, read_pf
from ..log import captured_output, logger
from ..metadata import base_metadata, now_iso, write_kv, write_metadata
from ..net import DownloadError, cached_text, get_json, get_text
from ..references import dataset_reference, reference
from ..species import Isotopologue, molecule_dirname, molecule_matches
from .base import Backend, DatasetChoiceError, NotFoundError, UpdateInfo

MASTER_URL = "https://www.exomol.com/db/exomol.all"
DB_URL = "https://www.exomol.com/db"
API_URL = "https://exomol.com/api/?molecule={molecule}&datatype=linelist"
CATALOGUE_MAX_AGE_DAYS = 7.0
#: dummy HITRAN molecule/isotopologue id written by PyExoCross (M=99, I=1)
SPECIES_ID = 991


@dataclass(frozen=True)
class DatasetInfo:
    """One line-list dataset of an isotopologue, as listed by the ExoMol API."""

    name: str
    description: str = ""
    recommended: bool = False
    has_states: bool = True  # PyExoCross needs <iso>__<dataset>.states.bz2


def parse_exomol_api(data: dict) -> dict[str, list[DatasetInfo]]:
    """Datasets per iso slug from an ExoMol API answer (``datatype=linelist``).

    The API keys isotopologues by formula ("(28Si)(16O)"); the iso slug is taken
    from the file URLs (``exomol.com/db/<molecule>/<slug>/<dataset>/<file>``).
    """
    out: dict[str, list[DatasetInfo]] = {}
    for iso_info in data.values():
        if not isinstance(iso_info, dict):
            continue
        for name, info in (iso_info.get("linelist") or {}).items():
            if not isinstance(info, dict):
                continue  # e.g. "data type": "line list"
            slug, has_states = None, False
            for f in info.get("files", []):
                parts = str(f.get("url", "")).split("/")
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
                )
            )
    return out


def format_dataset_options(options: list[DatasetInfo]) -> str:
    width = max((len(d.name) for d in options), default=0)
    rows = []
    for d in options:
        note = "" if d.has_states else " [no states file: PyExoCross cannot convert it]"
        rec = " (recommended)" if d.recommended else ""
        rows.append(f"  {d.name:{width}s}  {d.description}{rec}{note}")
    return "\n".join(rows)


def parse_exomol_all(text: str) -> tuple[str | None, list[Isotopologue]]:
    """Parse the ExoMol master file. Returns (master version, isotopologues)."""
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


def _pyexocross():
    # Import with the real sys.stdout: PyExoCross stores the stream it sees at import
    # time (pyexocross.base.log._ORIGINAL_STDOUT) and uses it for every later call.
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            import pyexocross
    except ImportError as exc:
        raise ImportError(
            "ExoMol support needs PyExoCross: pip install 'astrolinedata[exomol]'"
        ) from exc
    return pyexocross


def _pyexocross_version() -> str | None:
    try:
        return pkg_version("pyexocross")
    except PackageNotFoundError:
        return None


class ExomolBackend(Backend):
    name = "exomol"

    def __init__(self, config):
        super().__init__(config)
        self._catalogue: list[Isotopologue] | None = None
        self.master_version: str | None = None

    # ------------------------------------------------------------ catalogue
    def catalogue(self, refresh: bool = False) -> list[Isotopologue]:
        if self._catalogue is None or refresh:
            text = cached_text(MASTER_URL, self.cache_dir / "exomol.all", CATALOGUE_MAX_AGE_DAYS, refresh)
            self.master_version, entries = parse_exomol_all(text)
            if not entries:
                raise DownloadError(f"no isotopologues found in {MASTER_URL}")
            self._catalogue = entries
        return self._catalogue

    def _master_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Entries of exomol.all (only isotopologues with a recommended dataset)."""
        hits = super().list_species(molecule, refresh)
        if molecule is not None and not hits:  # also accept molecule names ("water")
            q = molecule.strip().casefold()
            hits = [e for e in self.catalogue(refresh) if any(q == n.casefold() for n in e.extra.get("names", []))]
        return hits

    def list_species(self, molecule: str | None = None, refresh: bool = False) -> list[Isotopologue]:
        """Isotopologues from exomol.all; for one molecule also those without a
        recommended dataset (one entry per dataset, from the ExoMol API).

        Recommended entries get ``extra["other_datasets"]``; API-only entries have
        ``extra["recommended"] = False``. Without network only exomol.all is used.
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
        entries = self._master_species(str(molecule))
        if not entries:
            raise NotFoundError(f"molecule {molecule!r} not found in ExoMol (see `astrolinedata list exomol`)")
        return entries

    def datasets(self, molecule: str, refresh: bool = False) -> dict[str, list[DatasetInfo]]:
        """All line-list datasets of a molecule per iso slug (ExoMol API, cached)."""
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
        """
        entries = self._entries(molecule)
        formula = entries[0].molecule
        key = None if isotopologue is None else str(isotopologue).strip()
        if key is None:
            entry = entries[0]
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
        return self.cache_dir / iso.molecule / iso.iso_slug / iso.dataset

    def _have_raw(self, iso: Isotopologue) -> bool:
        raw = self._raw_dir(iso)
        return (
            (raw / f"{iso.name}.def.json").is_file()
            and (raw / f"{iso.name}.states.bz2").is_file()
            and any(raw.glob(f"{iso.name}*.trans.bz2"))
        )

    def download(self, iso: Isotopologue, force: bool = False) -> None:
        raw = self._raw_dir(iso)
        if self._have_raw(iso) and not force:
            logger.info("ExoMol %s: using cached data %s", iso.name, raw)
            return
        px = _pyexocross()
        log = self.log_path(f"download_{iso.name}")
        logger.info("ExoMol %s: downloading with PyExoCross ...", iso.name)
        try:
            with captured_output(log), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                px.download(
                    database="ExoMol",
                    file_path=str(self.cache_dir) + "/",
                    species_info={iso.molecule: {iso.iso_slug: {"dataset": [iso.dataset]}}},
                    download=True,
                )
        except Exception as exc:
            raise DownloadError(f"PyExoCross download failed for {iso.name}: {exc} (log: {log})") from exc
        if not self._have_raw(iso):
            raise DownloadError(f"ExoMol download of {iso.name} incomplete (log: {log})")
        info = {"date": now_iso(), "url": f"{DB_URL}/{iso.molecule}/{iso.iso_slug}/{iso.dataset}/"}
        (raw / "astrolinedata_download.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")

    # ------------------------------------------------------------ convert
    def convert(self, iso: Isotopologue) -> Path:
        if not self._have_raw(iso):
            raise FileNotFoundError(f"no cached ExoMol data for {iso.name}; download first")
        raw = self._raw_dir(iso)
        definition = json.loads((raw / f"{iso.name}.def.json").read_text(encoding="utf-8"))
        dl_path = raw / "astrolinedata_download.json"
        dl = json.loads(dl_path.read_text(encoding="utf-8")) if dl_path.is_file() else {}

        tstep, tmax = self.config.pf_tstep, self.config.pf_tmax
        if not float(tstep).is_integer() or not float(tmax).is_integer():
            raise ValueError("PyExoCross needs integer partition_function.tstep and tmax")
        if self.config.pf_tmin != tstep:
            logger.warning("PyExoCross starts the temperature grid at tstep=%g K; tmin is ignored", tstep)

        work = self.cache_dir / "_work" / iso.name
        if work.exists():
            shutil.rmtree(work)
        work.mkdir(parents=True)
        px = _pyexocross()
        log = self.log_path(f"convert_{iso.name}")
        common = dict(
            database="ExoMol",
            molecule=iso.molecule,
            isotopologue=iso.iso_slug,
            dataset=iso.dataset,
            species_id=SPECIES_ID,
            read_path=str(self.cache_dir) + "/",
            save_path=str(work) + "/",
        )
        logger.info("ExoMol %s: converting with PyExoCross ...", iso.name)
        try:
            with captured_output(log), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                px.conversion(conversion_format="HITRAN", **common)
                px.partition_functions(ntemp=int(tstep), tmax=int(tmax), **common)
        except Exception as exc:
            raise RuntimeError(f"PyExoCross conversion failed for {iso.name}: {exc} (log: {log})") from exc

        src_par = work / "conversion" / "ExoMol2HITRAN" / f"{iso.name}.par"
        src_pf = work / "partition" / f"{iso.name}.pf"
        for src in (src_par, src_pf):
            if not src.is_file():
                raise RuntimeError(f"PyExoCross did not write {src} (log: {log})")

        paths = self.output_paths(iso)
        paths["par"].parent.mkdir(parents=True, exist_ok=True)
        shutil.move(src_par, paths["par"])
        add_count_header(src_pf, paths["pf"])
        def_copy = paths["par"].with_name(f"{iso.name}.def.json")
        shutil.copyfile(raw / f"{iso.name}.def.json", def_copy)
        shutil.rmtree(work)

        check = check_par(paths["par"])
        if not check.ok:
            logger.warning(
                "%s: %d of %d lines are not 160 characters long (kept as written by PyExoCross)",
                paths["par"], check.n_bad, check.n_lines,
            )
        temps, _ = read_pf(paths["pf"])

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
                "files": {**{ext: p.name for ext, p in paths.items()}, "def": def_copy.name},
                "recommended_dataset": bool(iso.extra.get("recommended", False)),
                "line_list": {
                    "source": "ExoMol, converted to HITRAN .par by PyExoCross (unchanged)",
                    "tool_version": _pyexocross_version(),
                    "species_id": SPECIES_ID,
                    "intensity_reference_temperature": 296.0,
                    "broadening_defaults": definition.get("broad"),
                    "n_transitions_exomol": dataset_info.get("transitions", {}).get("number_of_transitions"),
                },
                "partition_function": {
                    "source": "PyExoCross (computed from the ExoMol states file)",
                    "tool_version": _pyexocross_version(),
                    "tmin": float(temps[0]),
                    "tmax": float(temps[-1]),
                    "tstep": tstep,
                    "n": len(temps),
                    "native_tmax": definition.get("partition_function", {}).get(
                        "max_partition_function_temperature"
                    ),
                    "dataset_max_temperature": dataset_info.get("max_temperature"),
                },
                "download": {"date": dl.get("date"), "url": dl.get("url")},
                "references": [reference("Tennyson2024")]
                + ([dataset_reference(f"ExoMol_{iso.name}", doi, f"ExoMol line list {iso.dataset} ({iso.iso_slug})")] if doi else [])
                + [reference("Zhang2024")],
            }
        )
        write_metadata(paths["json"], meta)
        write_kv(paths["kv"], meta)
        logger.info("ExoMol %s: wrote %s", iso.name, paths["par"])
        return paths["json"]

    # ------------------------------------------------------------ updates
    def check_updates(self) -> list[UpdateInfo]:
        local = self.local_metadata()
        if not local:
            return []
        reports: list[UpdateInfo] = []
        try:
            text = get_text(MASTER_URL)
            master_version, entries = parse_exomol_all(text)
            recommended = {e.iso_slug: e for e in entries}
        except (DownloadError, ValueError) as exc:
            recommended = {}
            reports.append(UpdateInfo(database=self.name, title="Could not read exomol.all", details=str(exc)))

        for _, meta in local:
            molecule, slug, dataset = meta["molecule"], meta["isotopologue"], meta["dataset"]
            name = f"{slug}__{dataset}"
            url = f"{DB_URL}/{molecule}/{slug}/{dataset}/{name}.def.json"
            try:
                remote_version = str(get_json(url)["dataset"]["version"])
            except (DownloadError, KeyError, TypeError) as exc:
                reports.append(
                    UpdateInfo(database=self.name, title=f"Could not check {name}", details=str(exc), species=[name])
                )
                continue
            local_version = str(meta.get("database_version"))
            if remote_version != local_version:
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"New version of the ExoMol dataset {dataset} for {slug}",
                        date=remote_version,
                        species=[name],
                        local_version=local_version,
                        remote_version=remote_version,
                    )
                )
            rec = recommended.get(slug)
            if rec is not None and rec.dataset != dataset and molecule_matches(molecule, rec.molecule):
                reports.append(
                    UpdateInfo(
                        database=self.name,
                        title=f"ExoMol recommends the dataset {rec.dataset} for {slug}",
                        details=f"local dataset: {dataset}",
                        species=[name],
                        remote_version=rec.version,
                    )
                )
        return reports
