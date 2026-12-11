"""References: the DOI text written into data files."""

from astrolinedata.references import doi_text


def test_doi_text_adds_prefix() -> None:
    assert doi_text("10.1111/j.1365-2966.2012.21601.x") == "doi:10.1111/j.1365-2966.2012.21601.x"


def test_doi_text_keeps_existing_prefix_and_strips() -> None:
    assert doi_text(" doi:10.1046/j.1365-8711.2001.04480.x ") == "doi:10.1046/j.1365-8711.2001.04480.x"
    assert doi_text("DOI:10.1/x") == "DOI:10.1/x"


def test_doi_text_empty() -> None:
    assert doi_text("") == ""
    assert doi_text("  ") == ""
