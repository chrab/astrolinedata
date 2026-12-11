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
    "Schoier2005": {
        "doi": "10.1051/0004-6361:20041729",
        "note": "LAMDA database (Leiden Atomic and Molecular Database)",
        "bibtex": """@article{Schoier2005,
  author  = {Sch{\\"o}ier, F. L. and van der Tak, F. F. S. and van Dishoeck, E. F.
             and Black, J. H.},
  title   = {{An atomic and molecular database for analysis of submillimetre line
             observations}},
  journal = {Astronomy and Astrophysics},
  volume  = {432},
  pages   = {369--379},
  year    = {2005},
  doi     = {10.1051/0004-6361:20041729},
}""",
    },
    "vanderTak2020": {
        "doi": "10.3390/atoms8020015",
        "note": "LAMDA database (current status)",
        "bibtex": """@article{vanderTak2020,
  author  = {van der Tak, F. F. S. and Lique, F. and Faure, A. and Black, J. H.
             and van Dishoeck, E. F.},
  title   = {{The Leiden Atomic and Molecular Database (LAMDA): Current Status,
             Recent Updates, and Future Plans}},
  journal = {Atoms},
  volume  = {8},
  number  = {2},
  pages   = {15},
  year    = {2020},
  doi     = {10.3390/atoms8020015},
}""",
    },
    "Faure2025": {
        "doi": "10.1051/0004-6361/202554403",
        "note": "EMAA database (Excitation of Molecules and Atoms for Astrophysics)",
        "bibtex": """@article{Faure2025,
  author  = {Faure, A. and Bacmann, A. and Jacquot, R.},
  title   = {{Excitation of Molecules and Atoms for Astrophysics (EMAA): A spectroscopic
             and collisional database}},
  journal = {Astronomy and Astrophysics},
  volume  = {700},
  pages   = {A266},
  year    = {2025},
  doi     = {10.1051/0004-6361/202554403},
}""",
    },
    "EMAA": {
        "doi": "10.17178/EMAA",
        "note": "EMAA database (dataset DOI requested by EMAA's citation policy)",
        "bibtex": """@misc{EMAA,
  title        = {{EMAA: Excitation of Molecules and Atoms for Astrophysics}},
  howpublished = {\\url{https://emaa.osug.fr}},
  note         = {Observatoire des Sciences de l'Univers de Grenoble (OSUG)},
  doi          = {10.17178/EMAA},
}""",
    },
    "Dere1997": {
        "doi": "10.1051/aas:1997368",
        "note": "CHIANTI database (original paper)",
        "bibtex": """@article{Dere1997,
  author  = {Dere, K. P. and Landi, E. and Mason, H. E. and Monsignori Fossi, B. C.
             and Young, P. R.},
  title   = {{CHIANTI - an atomic database for emission lines}},
  journal = {Astronomy and Astrophysics Supplement Series},
  volume  = {125},
  pages   = {149},
  year    = {1997},
  doi     = {10.1051/aas:1997368},
}""",
    },
    "Dufresne2024": {
        "doi": "10.3847/1538-4357/ad6765",
        "note": "CHIANTI database, version 11",
        "bibtex": """@article{Dufresne2024,
  author  = {Dufresne, R. P. and Del Zanna, G. and Young, P. R. and Dere, K. P.
             and Deliporanidou, E. and Barnes, W. T. and Landi, E.},
  title   = {{CHIANTI---An Atomic Database for Emission Lines---Paper. XVIII. Version 11,
             Advanced Ionization Equilibrium Models: Density and Charge Transfer Effects}},
  journal = {The Astrophysical Journal},
  volume  = {974},
  pages   = {71},
  year    = {2024},
  doi     = {10.3847/1538-4357/ad6765},
}""",
    },
    "Muller2005": {
        "doi": "10.1016/j.molstruc.2005.01.027",
        "note": "CDMS (Cologne Database for Molecular Spectroscopy)",
        "bibtex": """@article{Muller2005,
  author  = {M{\\"u}ller, H. S. P. and Schl{\\"o}der, F. and Stutzki, J. and Winnewisser, G.},
  title   = {{The Cologne Database for Molecular Spectroscopy, CDMS: a useful tool for
             astronomers and spectroscopists}},
  journal = {Journal of Molecular Structure},
  volume  = {742},
  pages   = {215},
  year    = {2005},
  doi     = {10.1016/j.molstruc.2005.01.027},
}""",
    },
    "Endres2016": {
        "doi": "10.1016/j.jms.2016.03.005",
        "note": "CDMS in the Virtual Atomic and Molecular Data Centre (VAMDC)",
        "bibtex": """@article{Endres2016,
  author  = {Endres, C. P. and Schlemmer, S. and Schilke, P. and Stutzki, J.
             and M{\\"u}ller, H. S. P.},
  title   = {{The Cologne Database for Molecular Spectroscopy, CDMS, in the Virtual Atomic
             and Molecular Data Centre, VAMDC}},
  journal = {Journal of Molecular Spectroscopy},
  volume  = {327},
  pages   = {95},
  year    = {2016},
  doi     = {10.1016/j.jms.2016.03.005},
}""",
    },
    "Dubernet2024": {
        "doi": "10.1051/0004-6361/202348233",
        "note": "BASECOL database of collisional data",
        "bibtex": """@article{Dubernet2024,
  author  = {Dubernet, M. L. and others},
  title   = {{BASECOL2023 scientific content}},
  journal = {Astronomy and Astrophysics},
  volume  = {683},
  pages   = {A40},
  year    = {2024},
  doi     = {10.1051/0004-6361/202348233},
}""",
    },
    "Faure2012": {
        "doi": "10.1111/j.1365-2966.2012.21601.x",
        "note": "statistical split of collision rates",
        "bibtex": """@article{Faure2012,
  author  = {Faure, A. and Lique, F.},
  title   = {{The impact of collisional rate coefficients on molecular hyperfine
             selective excitation}},
  journal = {Monthly Notices of the Royal Astronomical Society},
  volume  = {425},
  pages   = {740},
  year    = {2012},
  doi     = {10.1111/j.1365-2966.2012.21601.x},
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


def doi_text(doi: str) -> str:
    """Return a DOI as astrolinedata writes it into a data file: ``doi:10....``.

    Use it for references that astrolinedata puts into a file itself (not for text
    copied from a database). The prefix marks the DOI clearly for readers and tools
    such as ``pylamda bib``. A DOI that already has the prefix is not changed.

    Parameters
    ----------
    doi : str
        The DOI (``10.1111/j.1365-2966.2012.21601.x``).

    Returns
    -------
    str
        ``doi:`` + the DOI; an empty text for an empty DOI.
    """
    doi = doi.strip()
    if not doi:
        return ""
    return doi if doi.lower().startswith("doi:") else f"doi:{doi}"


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
