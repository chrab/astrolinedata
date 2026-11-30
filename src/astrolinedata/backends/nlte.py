"""Common base of the NLTE backends (LAMDA, EMAA).

NLTE data are energy levels, Einstein A coefficients and collision rate coefficients in
the LAMDA/RADEX format, read and written with pylamda. Per dataset, the backends write

* ``<name>.dat``: the data in one normalised LAMDA layout (``pylamda.write``), with
  the references in EMAA's ``-- Ref:`` style and the source after the data;
* ``<name>.json``: the metadata (as for line lists, plus levels, lines and collision
  partners);
* ``<name>.kv``: the scalar metadata for Fortran (:data:`~astrolinedata.metadata.NLTE_KV_KEYS`).

``<name>`` is ``[<spin_isomer>-]<iso_slug>__<dataset>``
(:attr:`~astrolinedata.species.Isotopologue.name`). The LAMDA format is followed strictly:
only the collision partners 1-7, each once; a file with other partners (e.g. EMAA's
p-H2O, o-H2O, CO) is not supported (:func:`check_supported`). The original file
stays in the download cache. There is no FITS output for NLTE data. Design:
``docs/design_nlte.md``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from pathlib import Path

from pylamda import LamdaData, find_dois, verify
from pylamda import write as write_lamda

from ..log import logger
from ..metadata import base_metadata, write_kv, write_metadata
from ..references import dataset_reference, reference
from ..species import DEFAULT_MASS_NUMBER, Isotopologue
from .base import Backend, DatasetChoiceError, NotFoundError, NuRange

#: Short spellings of spin isomers -> the names used in :attr:`Isotopologue.spin_isomer`;
#: ``"none"`` -> ``""``: datasets without spin isomer.
SPIN_ISOMERS = {"ortho": "ortho", "o": "ortho", "para": "para", "p": "para", "meta": "meta", "m": "meta",
                "a": "A", "e": "E", "none": ""}


@dataclass
class DatasetOption:
    """One dataset offered in a :class:`~astrolinedata.backends.base.DatasetChoiceError`.

    Attributes
    ----------
    name : str
        Dataset name to pass as ``dataset``.
    description : str
        What the dataset is (isotopologue, spin isomer, variant).
    """

    name: str
    description: str


def split_spin_isomer(isotopologue: str | None) -> tuple[str | None, str | None]:
    """Split an isotopologue request into iso slug and spin isomer prefix.

    ``"ortho-1H2-16O"`` -> ``("1H2-16O", "ortho")``, ``"p-1H2-16O"`` -> ``("1H2-16O", "para")``,
    ``"para"`` -> ``(None, "para")``, ``"12C-16O"`` -> ``("12C-16O", None)``.

    Parameters
    ----------
    isotopologue : str or None
        Iso slug, optionally with a spin isomer prefix (any spelling of
        :data:`SPIN_ISOMERS` except ``none``) followed by ``-`` and a digit.

    Returns
    -------
    tuple of (str or None, str or None)
        The iso slug (None if not given) and the spin isomer (None if there is no
        prefix).
    """
    if isotopologue is None:
        return None, None
    text = str(isotopologue).strip()
    head, sep, rest = text.partition("-")
    isomer = SPIN_ISOMERS.get(head.casefold())
    if isomer and (sep == "" or rest[:1].isdigit()):
        return (rest or None), isomer
    return text, None


def parse_spin_isomer(spin_isomer: str | None) -> str | None:
    """The spin isomer of a request in the form of :attr:`Isotopologue.spin_isomer`.

    Parameters
    ----------
    spin_isomer : str or None
        ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"``, a short form (``o``,
        ``p``, ``m``) or ``"none"`` (datasets without spin isomer); case is ignored.

    Returns
    -------
    str or None
        ``"ortho"``, ``"para"``, ``"meta"``, ``"A"``, ``"E"``, ``""`` for ``"none"``,
        or None (any spin isomer) if ``spin_isomer`` is None.

    Raises
    ------
    NotFoundError
        If the spin isomer is unknown.
    """
    if spin_isomer is None:
        return None
    isomer = SPIN_ISOMERS.get(str(spin_isomer).strip().casefold())
    if isomer is None:
        raise NotFoundError(f"unknown spin isomer {spin_isomer!r} (ortho, para, meta, A, E, none)")
    return isomer


def isomer_matches(entry_isomer: str | None, isomer: str | None) -> bool:
    """Whether a dataset's spin isomer fits a request.

    Parameters
    ----------
    entry_isomer : str or None
        Spin isomer of the dataset (:attr:`Isotopologue.spin_isomer`).
    isomer : str or None
        The request, from :func:`parse_spin_isomer`: None (any) matches all datasets,
        ``""`` those without spin isomer.

    Returns
    -------
    bool
        Whether the dataset fits.
    """
    return isomer is None or (entry_isomer or "") == isomer


def is_main_slug(slug: str) -> bool:
    """Whether an iso slug uses only the main isotope of each element (``12C-16O``).

    Parameters
    ----------
    slug : str
        Iso slug (``"13C-16O"``, ``"1H2-16O"``).

    Returns
    -------
    bool
        True if every isotope is the main one of its element
        (:data:`~astrolinedata.species.DEFAULT_MASS_NUMBER`); False for an empty slug.
    """
    parts = re.findall(r"(\d+)([A-Z][a-z]?)", slug)
    return bool(parts) and all(DEFAULT_MASS_NUMBER.get(el) == int(a) for a, el in parts)


def format_options(options: list[DatasetOption]) -> str:
    """The options of a :class:`DatasetChoiceError`, one per line.

    Parameters
    ----------
    options : list of DatasetOption
        The options.

    Returns
    -------
    str
        One indented line per option, names aligned, then the description.
    """
    width = max((len(o.name) for o in options), default=0)
    return "\n".join(f"  {o.name:<{width}}  {o.description}" for o in options)


class NlteBackend(Backend):
    """Base class of the LAMDA and EMAA backends (LAMDA-format NLTE data).

    Provides the output paths (``.dat``, ``.json``, ``.kv``), the metadata and the
    writing of a ``pylamda.LamdaData``; subclasses implement
    the catalogue, :meth:`find`, :meth:`download`, :meth:`convert` (reading the raw
    file and calling :meth:`_write_nlte`) and :meth:`check_updates`.
    """

    kind = "nlte"
    #: References of the database itself (keys of :data:`~astrolinedata.references.REFERENCES`).
    database_references: tuple[str, ...] = ()
    #: The backend takes ``numax`` of a download as the highest level energy [cm-1]
    #: (passed to :meth:`convert` as ``nu_range = (0, numax)``). CHIANTI has its own
    #: setting (``[chianti] e_max``).
    numax_levels: bool = False

    def output_paths(
        self, iso: Isotopologue, nu_range: NuRange | None = None, smin: float | None = None
    ) -> dict[str, Path]:
        """Paths of the output files: ``"dat"``, ``"json"`` and ``"kv"``.

        Parameters
        ----------
        iso : Isotopologue
            The dataset.
        nu_range, smin : None
            Not available for NLTE data (ValueError otherwise).

        Returns
        -------
        dict of str to pathlib.Path
            ``<output_dir>/<molecule_dir>/<iso.name>.<ext>``.
        """
        self._no_selection(nu_range, smin)
        directory = self.output_dir / iso.molecule_dir
        return {ext: directory / f"{iso.name}.{ext}" for ext in ("dat", "json", "kv")}

    def select(
        self,
        molecule: str,
        isotopologue: str | None = None,
        dataset: str | None = None,
        spin_isomer: str | None = None,
        all_isotopologues: bool = False,
    ) -> list[Isotopologue]:
        """The datasets to download for a request (used by :func:`astrolinedata.api.download`).

        Parameters
        ----------
        molecule, isotopologue, spin_isomer : str or None
            As for :meth:`find`. ``isotopologue`` may carry the spin isomer as prefix
            (``"ortho-1H2-16O"``).
        dataset : str or None, optional
            A dataset name (as for :meth:`find`), or ``"all"``: all current datasets
            of the selected isotopologue(s). Default: the only dataset; with several,
            :meth:`find` raises :class:`DatasetChoiceError`.
        all_isotopologues : bool, optional
            All isotopologues *and spin isomers* of the molecule. Combinations for which
            the dataset cannot be chosen (several and none given) are skipped with a
            warning.

        Datasets not assigned to an isotopologue (LAMDA files that are not in the table
        of the package) are included with ``all_isotopologues``, and when the molecule
        has no others; otherwise they are named in a warning.

        Returns
        -------
        list of Isotopologue
            One entry per dataset.

        Raises
        ------
        NotFoundError, DatasetChoiceError
            As :meth:`find`; with ``all_isotopologues`` only if nothing is left.
        """
        want_all = dataset is not None and str(dataset).strip().lower() == "all"
        if not all_isotopologues and not want_all:
            return [self.find(molecule, isotopologue, dataset, spin_isomer=spin_isomer)]
        slug, prefix = split_spin_isomer(isotopologue)
        isomer = prefix or parse_spin_isomer(spin_isomer)
        listed = self.list_species(molecule)
        if not listed:
            self.find(molecule)  # raises a helpful NotFoundError
            raise NotFoundError(f"{self.name}: no datasets for {molecule}")
        entries = [e for e in listed if e.iso_slug]
        # datasets not assigned to an isotopologue (LAMDA files missing from the table):
        # each is its own dataset; they are all the molecule has if nothing is assigned
        unmapped = [e for e in listed if not e.iso_slug and isomer_matches(e.spin_isomer, isomer)]
        if not entries and slug is None:
            all_isotopologues = True
        elif unmapped and not all_isotopologues:
            logger.warning(
                "%s %s: not assigned to an isotopologue, so not included: %s (choose one with --dataset NAME)",
                self.name, molecule, ", ".join(e.dataset for e in unmapped),
            )
            unmapped = []
        if not all_isotopologues:
            if slug is None:
                mains = [e for e in entries if is_main_slug(e.iso_slug)]
                slug = (mains or entries)[0].iso_slug
            entries = [e for e in entries if e.iso_slug.casefold() == slug.casefold()]
        entries = [e for e in entries if isomer_matches(e.spin_isomer, isomer)]
        if dataset is not None and not want_all:
            unmapped = [e for e in unmapped if e.dataset.casefold() == str(dataset).strip().casefold()]
        if not entries and not unmapped:
            raise NotFoundError(f"{self.name}: no {isomer + '-' if isomer else ''}{slug or ''} datasets for {molecule}"
                                + (" without spin isomer" if isomer == "" else ""))
        if want_all:
            return entries + unmapped
        out, skipped = [], []
        for slug_, isomer_ in dict.fromkeys((e.iso_slug, e.spin_isomer) for e in entries):
            try:
                # "none", not None: find() takes None as any isomer
                out.append(self.find(molecule, slug_, dataset, spin_isomer=isomer_ or "none"))
            except (DatasetChoiceError, NotFoundError) as exc:
                logger.warning("skipping %s%s: %s", f"{isomer_}-" if isomer_ else "", slug_, str(exc).splitlines()[0])
                skipped.append(exc)
        out += unmapped
        if not out:
            raise skipped[0]
        return out

    @staticmethod
    def _no_selection(nu_range, smin) -> None:
        if nu_range is not None or smin is not None:
            raise ValueError("a wavenumber range or intensity cutoff is not available for NLTE data")

    def _write_nlte(self, iso: Isotopologue, data: LamdaData, meta_extra: dict) -> Path:
        """Keep the standard partners, write ``.dat``, ``.kv`` and ``.json``; return the ``.json``.

        Parameters
        ----------
        iso : Isotopologue
            The dataset (``version`` set by the backend).
        data : LamdaData
            The data read from the raw file, with ``source`` set.
        meta_extra : dict
            Backend-specific metadata (``download``, ``source``, ...), merged last.
        """
        if self.config.output_format != "par":
            logger.info("NLTE data are written as LAMDA .dat files (format %r does not apply)",
                        self.config.output_format)
        check_supported(data, iso.name)
        paths = self.output_paths(iso)
        paths["dat"].parent.mkdir(parents=True, exist_ok=True)
        write_lamda(data, paths["dat"])

        if iso.mass is None:
            iso = replace(iso, mass=data.mass)
        meta = base_metadata(iso)
        meta.update(nlte_metadata(data))
        meta["references"] = [reference(k) for k in self.database_references] + data_references(iso, data)
        meta.update(meta_extra)
        meta["output_format"] = "lamda"
        meta["files"] = {ext: paths[ext].name for ext in ("dat", "json", "kv")}
        write_kv(paths["kv"], meta)
        write_metadata(paths["json"], meta)
        logger.info("%s %s: wrote %s", self.name, iso.name, paths["dat"])
        return paths["json"]


#: pylamda checks that make a file unsupported: a partner ID outside 1-7 (C01), the same ID
#: twice (C03), a partner text naming a partner outside the format (C11, e.g. EMAA's
#: p-H2O, o-H2O, CO).
UNSUPPORTED_CHECKS = ("C01", "C03", "C11")


def check_supported(data: LamdaData, what: str) -> None:
    """Raise ValueError if the data have collision partners outside the LAMDA format.

    astrolinedata follows the LAMDA format strictly: only the partners 1-7, each once.
    Files with other partners (e.g. EMAA's p-H2O, o-H2O or CO, written with the IDs of
    p-H2, o-H2 and H) are not supported.

    Parameters
    ----------
    data : LamdaData
        The data as read.
    what : str
        Name of the dataset or file for the message.

    Raises
    ------
    ValueError
        If ``pylamda.verify`` reports one of :data:`UNSUPPORTED_CHECKS`.
    """
    issues = verify(data, select=list(UNSUPPORTED_CHECKS), physics=False, catalogue=False)
    if issues:
        reasons = "; ".join(f"{i.code} {i.message}" for i in issues)
        raise ValueError(f"{what}: not supported: collision partners outside the LAMDA format ({reasons})")


def log_issues(path, data: LamdaData) -> None:
    """Log the structure issues pylamda's reader found in a raw file (as warnings)."""
    for issue in data.issues:
        logger.warning("%s: %s", path, issue)


def nlte_metadata(data: LamdaData) -> dict:
    """The NLTE part of the metadata of one dataset.

    Parameters
    ----------
    data : LamdaData
        The data as written.

    Returns
    -------
    dict
        ``kind`` ("nlte"), ``n_levels``, ``n_lines``, ``e_max`` [cm-1] (None without
        levels), ``level_type``, ``level_reference``, ``line_reference``, ``dataset_doi``,
        ``collision_partners`` (per partner: ``name``, ``id``, ``n_transitions``,
        ``t_min``, ``t_max`` [K], ``reference``, ``dois``).
    """
    return {
        "kind": "nlte",
        "n_levels": data.n_levels,
        "n_lines": data.n_lines,
        "e_max": float(data.level_energy.max()) if data.n_levels else None,
        "level_type": data.level_type or None,
        "level_reference": data.level_reference or None,
        "line_reference": data.line_reference or None,
        "dataset_doi": data.dataset_doi,
        "collision_partners": [
            {
                "name": c.partner,
                "id": c.partner_id,
                "n_transitions": c.n_transitions,
                "t_min": float(c.temperatures[0]),
                "t_max": float(c.temperatures[-1]),
                "reference": c.reference,
                "dois": find_dois(c.reference),
            }
            for c in data.collisions
        ],
    }


def data_references(iso: Isotopologue, data: LamdaData) -> list[dict]:
    """References with a DOI found in the data (dataset, levels, collision partners).

    References without a DOI stay as text in the metadata (``level_reference``,
    ``line_reference``, ``collision_partners[].reference``).

    Parameters
    ----------
    iso : Isotopologue
        The dataset (database and name go into the keys and notes).
    data : LamdaData
        The data.

    Returns
    -------
    list of dict
        One reference per DOI (:func:`~astrolinedata.references.dataset_reference`, for
        :func:`~astrolinedata.api.export_references`). The key of an EMAA dataset DOI
        is its suffix (``EMAA_CO_Rotation_3d0e1a5c``), others are
        ``<database>_<name>_<n>``; the note says what the reference is for.
    """
    by_doi: dict[str, list[str]] = {}
    for ref in data.references():
        what = {"dataset": "dataset", "levels": "levels and radiative data", "lines": "radiative transitions"}.get(
            ref["role"], f"collision rates with {ref['partner']}"
        )
        for doi in ref["dois"]:
            by_doi.setdefault(doi, []).append(what)
    out = []
    for i, (doi, whats) in enumerate(by_doi.items(), 1):
        note = f"{iso.database} {iso.name}: {', '.join(dict.fromkeys(whats))}"
        # EMAA dataset DOIs (10.17178/EMAA_CO_Rotation_3d0e1a5c) name themselves
        key = doi.split("/", 1)[1] if doi.startswith("10.17178/EMAA_") else f"{iso.database}_{iso.name}_{i}"
        out.append(dataset_reference(re.sub(r"[^A-Za-z0-9_.:+-]", "_", key), doi, note))
    return out
