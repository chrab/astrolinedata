"""References that must be cited when using the data.

This module holds the BibTeX entries of the databases and tools
(:data:`REFERENCES`), helpers that turn them into the ``references`` entries of
the metadata, and :func:`export_bibtex`, which collects the references of several
isotopologues into one ``.bib`` file.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable

#: Known references by BibTeX key. Each value has the keys ``"doi"``, ``"note"`` (what the
#: reference is for) and ``"bibtex"`` (the full BibTeX entry). The DOIs were checked against
#: doi.org.
REFERENCES: dict[str, dict] = {
    "Gordon2026": {
        "doi": "10.1016/j.jqsrt.2026.109807",
        "note": "HITRAN2024 database",
        "bibtex": """@article{Gordon2026,
  author  = {Gordon, I. E. and Rothman, L. S. and Hargreaves, R. J. and Gomez, F. M.
             and Bertin, T. and Hill, C. and Kochanov, R. V. and Tan, Y.
             and Wcis{\\l}o, P. and others},
  title   = {{The HITRAN2024 molecular spectroscopic database}},
  journal = {Journal of Quantitative Spectroscopy and Radiative Transfer},
  volume  = {353},
  pages   = {109807},
  year    = {2026},
  doi     = {10.1016/j.jqsrt.2026.109807},
}""",
    },
    "Gamache2025": {
        "doi": "10.1016/j.jqsrt.2025.109568",
        "note": "TIPS_2025 partition functions (HITRAN)",
        "bibtex": """@article{Gamache2025,
  author  = {Gamache, R. R. and Vispoel, B. and Tennyson, J. and Yurchenko, S. N.
             and Polyansky, O. L. and Gordon, I. E. and Hargreaves, R. J. and Huang, X.},
  title   = {{Partition sums for molecules and their isotopologues for HITRAN2024}},
  journal = {Journal of Quantitative Spectroscopy and Radiative Transfer},
  volume  = {345},
  pages   = {109568},
  year    = {2025},
  doi     = {10.1016/j.jqsrt.2025.109568},
}""",
    },
    "Kochanov2016": {
        "doi": "10.1016/j.jqsrt.2016.03.005",
        "note": "HAPI (HITRAN Application Programming Interface)",
        "bibtex": """@article{Kochanov2016,
  author  = {Kochanov, R. V. and Gordon, I. E. and Rothman, L. S. and Wcis{\\l}o, P.
             and Hill, C. and Wilzewski, J. S.},
  title   = {{HITRAN Application Programming Interface (HAPI): A comprehensive
             approach to working with spectroscopic data}},
  journal = {Journal of Quantitative Spectroscopy and Radiative Transfer},
  volume  = {177},
  pages   = {15--30},
  year    = {2016},
  doi     = {10.1016/j.jqsrt.2016.03.005},
}""",
    },
    "Tennyson2024": {
        "doi": "10.1016/j.jqsrt.2024.109083",
        "note": "ExoMol database (2024 release)",
        "bibtex": """@article{Tennyson2024,
  author  = {Tennyson, J. and Yurchenko, S. N. and Zhang, J. and others},
  title   = {{The 2024 release of the ExoMol database: Molecular line lists for
             exoplanet and other hot atmospheres}},
  journal = {Journal of Quantitative Spectroscopy and Radiative Transfer},
  volume  = {326},
  pages   = {109083},
  year    = {2024},
  doi     = {10.1016/j.jqsrt.2024.109083},
}""",
    },
    "Zhang2024": {
        "doi": "10.1093/rasti/rzae016",
        "note": "PyExoCross (ExoMol conversion tool)",
        "bibtex": """@article{Zhang2024,
  author  = {Zhang, J. and Tennyson, J. and Yurchenko, S. N.},
  title   = {{PyExoCross: a Python program for generating spectra and cross-sections
             from molecular line lists}},
  journal = {RAS Techniques and Instruments},
  volume  = {3},
  pages   = {257--287},
  year    = {2024},
  doi     = {10.1093/rasti/rzae016},
}""",
    },
}


def reference(key: str) -> dict:
    """Return one entry of :data:`REFERENCES` as a metadata reference.

    Parameters
    ----------
    key : str
        BibTeX key, e.g. ``"Gordon2026"``.

    Returns
    -------
    dict
        The keys ``"key"``, ``"doi"``, ``"note"`` and ``"bibtex"``.

    Raises
    ------
    KeyError
        If ``key`` is not in :data:`REFERENCES`.
    """
    ref = REFERENCES[key]
    return {"key": key, "doi": ref["doi"], "note": ref["note"], "bibtex": ref["bibtex"]}


def dataset_reference(key: str, doi: str, note: str) -> dict:
    """Return a minimal reference for a dataset known only by its DOI.

    Used e.g. for an ExoMol line list. The BibTeX entry is a ``@misc`` entry with
    only ``note`` and ``doi``.

    Parameters
    ----------
    key : str
        BibTeX key.
    doi : str
        DOI of the dataset.
    note : str
        Short description, e.g. ``"ExoMol line list EBJT (28Si-16O)"``.

    Returns
    -------
    dict
        The keys ``"key"``, ``"doi"``, ``"note"`` and ``"bibtex"``, as from
        :func:`reference`.
    """
    bibtex = f"@misc{{{key},\n  note = {{{note}}},\n  doi  = {{{doi}}},\n}}"
    return {"key": key, "doi": doi, "note": note, "bibtex": bibtex}


def export_bibtex(metadata: Iterable[dict], path: str | os.PathLike) -> int:
    """Write the deduplicated references of several metadata dicts to one ``.bib`` file.

    The ``references`` lists of all metadata dicts are merged; a reference whose
    BibTeX key was already seen is skipped. An existing file is overwritten; if there
    are no references, no file is written.

    Parameters
    ----------
    metadata : iterable of dict
        Metadata dicts (contents of ``.json`` files); dicts without ``references``
        are allowed.
    path : str or os.PathLike
        Output ``.bib`` file.

    Returns
    -------
    int
        Number of references written.
    """
    seen: dict[str, str] = {}
    for meta in metadata:
        for ref in meta.get("references", []):
            seen.setdefault(ref["key"], ref["bibtex"])
    if not seen:
        return 0
    Path(path).write_text("\n\n".join(seen.values()) + "\n", encoding="utf-8")
    return len(seen)
