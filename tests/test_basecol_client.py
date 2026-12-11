"""BASECOL API client and set records (stored responses, no network)."""

import json
import os
import time
from pathlib import Path

import pytest

from astrolinedata import net
from astrolinedata.basecol import client
from astrolinedata.basecol.sets import BasecolSet, basecol_set, partner_of, scheme_of

DATA = Path(__file__).parent / "data" / "basecol_web"


def load(name: str):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def entry_of(target: str, collision_id: int) -> dict:
    return next(e for e in load(f"search_{target}.json") if e["collisionID"] == collision_id)


def record(target: str, collision_id: int) -> BasecolSet:
    return basecol_set(entry_of(target, collision_id), load(f"information_{collision_id}.json"))


@pytest.fixture
def served(monkeypatch):
    """Serve the stored API responses; ``requests`` lists the URLs asked for."""
    state: dict = {"requests": [], "post": None}

    def get_json(url, timeout=None):
        state["requests"].append(url)
        if url.endswith("/elements"):
            return load("elements.json")
        if url.endswith("/information"):
            return load(f"information_{url.split('/')[-2]}.json")
        raise net.DownloadError(f"cannot fetch JSON from {url}: 404")

    def post_json(url, body, timeout=None):
        state["requests"].append(url)
        target = body["targets"][0]["value"]
        if state["post"] is not None:
            return state["post"]
        return load(f"search_{target}.json")

    def get_text(url, timeout=None):
        state["requests"].append(url)
        parts = url.split("/")
        kind, ident = ("rates", parts[-3]) if parts[-2] == "rates" else ("levels", parts[-3])
        path = DATA / f"{kind}_{ident}.txt"
        if not path.is_file():
            raise net.DownloadError(f"cannot fetch {url}: 404")
        return path.read_text(encoding="utf-8")

    monkeypatch.setattr(client, "get_json", get_json)
    monkeypatch.setattr(client, "post_json", post_json)
    monkeypatch.setattr(client, "get_text", get_text)
    return state


# ------------------------------------------------------------------ sets
def test_basecol_set_co_plus():
    s = record("CO+", 384)
    assert (s.id, s.partner, s.partner_id, s.scheme) == (384, "e", 4, "rotational")
    assert s.current and s.recommended and s.year == 2001
    assert (s.n_levels, s.t_range) == (5, (100.0, 10000.0))
    assert s.previous == 116 and s.case == "hundb"
    assert (s.target_table, s.collider_table) == (294, 67)
    assert s.rate_type == "state to state" and s.version_date == "2021-10-29"
    assert s.dois == ("10.1046/j.1365-8711.2001.04480.x",)


def test_old_version_is_not_current():
    s = record("CO+", 116)
    assert not s.current and s.previous is None and s.case == "dcs"


def test_partner_of():
    def element(name, symmetry):
        return {"designation": name, "symmetryName": symmetry}

    assert partner_of(element("H2", "para")) == ("p-H2", 2)
    assert partner_of(element("H2", "ortho")) == ("o-H2", 3)
    assert partner_of(element("H2", "none")) == ("H2", 1)
    assert partner_of(element("electron", "none")) == ("e", 4)
    assert partner_of(element("He", "none")) == ("He", 6)
    assert partner_of(element("H2O", "para")) == ("H2O", None)


def test_scheme_hyperfine():
    assert record("HCN", 526).scheme == "hyperfine"
    assert record("HCN", 245).scheme == "hyperfine"
    assert record("HCN", 345).scheme == "rotational"


def test_scheme_fine_structure_and_case():
    def info(title, comment=None):
        return {"energyTableTarget": {"title": title, "comment": comment}}

    assert scheme_of(info("Fine structure levels of C")) == "fine"
    assert scheme_of(info("levels", "the Fine-Structure split")) == "fine"
    assert scheme_of(info("HYPERFINE levels")) == "hyperfine"
    assert scheme_of(info("levels", "hyperfine and fine structure")) == "hyperfine"
    assert scheme_of(info("Rotational levels")) == "rotational"


def test_title_without_levels_and_t_range():
    entry = dict(entry_of("HCN", 66), title="Some title without the pattern")
    s = basecol_set(entry, load("information_156.json"))
    assert s.n_levels is None and s.t_range is None


def test_hcn_recommended_per_partner():
    current = [e for e in load("search_HCN.json") if e["isVisible"] and e["isLastVersion"]]
    sets = {
        e["collisionID"]: basecol_set(e, load(f"information_{e['collisionID']}.json"))
        for e in current
        if e["isRecommended"]
    }
    assert set(sets) == {242, 245, 156, 189, 210, 345, 329, 525, 526}
    by_partner = {}
    for s in sets.values():
        by_partner.setdefault(s.partner, set()).add(s.id)
    assert by_partner == {"e": {242, 245}, "p-H2": {189, 345, 526}, "o-H2": {210, 525}, "He": {156}, "H2O": {329}}
    assert sets[329].partner_id is None
    assert (sets[526].n_levels, sets[526].t_range) == (34, (5.0, 500.0))


def test_basecol_set_missing_key():
    info = load("information_384.json")
    del info["energyTableCollider"]
    with pytest.raises(net.DownloadError, match=r"BASECOL API.*384.*may have changed"):
        basecol_set(entry_of("CO+", 384), info)


# ------------------------------------------------------------------ client
def test_elements_and_search(served, tmp_path):
    names = {e["designation"] for e in client.elements(tmp_path)}
    assert {"CO+", "HCN", "H2", "electron"} <= names
    hits = client.search_target("CO+", tmp_path)
    assert [h["collisionID"] for h in hits] == [116, 384]
    assert served["requests"] == [client.API_URL + "elements", client.API_URL + "collisions/search"]
    assert (tmp_path / "elements.json").is_file() and (tmp_path / "search" / "CO+.json").is_file()


def test_search_body(served, monkeypatch, tmp_path):
    seen = {}

    def post_json(url, body, timeout=None):
        seen["body"] = body
        return []

    monkeypatch.setattr(client, "post_json", post_json)
    client.search_target("CO+", tmp_path)
    assert seen["body"] == {
        "yearMin": "", "yearMax": "", "targets": [{"value": "CO+", "operator": "OR"}], "colliders": [],
        "targetSymmetries": [], "colliderSymmetries": [], "processes": [], "authors": [],
    }


def test_information(served, tmp_path):
    info = client.information(384, tmp_path)
    assert info["energyTableCollider"]["symmetricElement"]["designation"] == "electron"
    assert served["requests"] == [client.API_URL + "collision/id/384/information"]
    assert (tmp_path / "information" / "384.json").is_file()


def test_rates_and_levels_text(served):
    assert "number of temperatures" in client.rates_text(384)
    assert "Hyperfine energy levels" in client.levels_text(423)
    assert served["requests"] == [
        client.API_URL + "collision/id/384/rates/basecoltext",
        client.API_URL + "energytable/id/423/levels/basecoltext",
    ]


def test_search_cached(served, tmp_path):
    first = client.search_target("HCN", tmp_path)
    second = client.search_target("HCN", tmp_path)
    assert first == second and len(served["requests"]) == 1
    client.search_target("HCN", tmp_path, refresh=True)
    assert len(served["requests"]) == 2


def test_cache_expires_after_seven_days(served, tmp_path):
    client.information(384, tmp_path)
    path = tmp_path / "information" / "384.json"
    old = time.time() - 8 * 86400
    os.utime(path, (old, old))
    client.information(384, tmp_path)
    assert len(served["requests"]) == 2


def test_stale_cache_used_if_api_fails(served, monkeypatch, tmp_path):
    client.information(384, tmp_path)
    path = tmp_path / "information" / "384.json"
    old = time.time() - 8 * 86400
    os.utime(path, (old, old))

    def fail(url, timeout=None):
        raise net.DownloadError("cannot fetch JSON: offline")

    monkeypatch.setattr(client, "get_json", fail)
    assert client.information(384, tmp_path)["collisionID"] == 384


def test_api_error_message(served, tmp_path):
    served["post"] = {"x": 1}
    with pytest.raises(net.DownloadError, match=r"BASECOL API .*collisions/search.*may have changed"):
        client.search_target("CO+", tmp_path)
    assert not (tmp_path / "search" / "CO+.json").exists()


def test_api_error_not_json(monkeypatch, tmp_path):
    def get_json(url, timeout=None):
        raise net.DownloadError(f"cannot fetch JSON from {url}: Expecting value")

    monkeypatch.setattr(client, "get_json", get_json)
    with pytest.raises(net.DownloadError, match=r"BASECOL API .*information.*may have changed"):
        client.information(384, tmp_path)


def test_api_error_wrong_type_of_information(monkeypatch, tmp_path):
    monkeypatch.setattr(client, "get_json", lambda url, timeout=None: [1, 2])
    with pytest.raises(net.DownloadError, match="BASECOL API"):
        client.information(384, tmp_path)


def test_text_error_names_api(monkeypatch):
    def get_text(url, timeout=None):
        raise net.DownloadError(f"cannot fetch {url}: 500")

    monkeypatch.setattr(client, "get_text", get_text)
    with pytest.raises(net.DownloadError, match=r"BASECOL API .*rates/basecoltext"):
        client.rates_text(384)


# ------------------------------------------------------------------ net.post_json
def test_post_json(monkeypatch):
    seen = {}

    class Resp:
        def raise_for_status(self):
            pass

        def json(self):
            return [1]

    def post(url, json=None, timeout=None, headers=None):
        seen.update(url=url, json=json, timeout=timeout, headers=headers)
        return Resp()

    monkeypatch.setattr(net.requests, "post", post)
    assert net.post_json("http://x/y", {"a": 1}, timeout=5) == [1]
    assert seen["json"] == {"a": 1} and seen["timeout"] == 5
    assert seen["headers"]["User-Agent"] == net.USER_AGENT


def test_post_json_invalid(monkeypatch):
    class Resp:
        def raise_for_status(self):
            pass

        def json(self):
            raise ValueError("no json")

    monkeypatch.setattr(net.requests, "post", lambda *a, **k: Resp())
    with pytest.raises(net.DownloadError, match="http://x/y"):
        net.post_json("http://x/y", {})
