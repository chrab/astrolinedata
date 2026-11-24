"""HTTP helpers: the pause between downloads (no network needed)."""

import pytest

from astrolinedata import net


@pytest.fixture
def clock(monkeypatch):
    """A fake clock: time.monotonic() returns ``now``; sleep() advances it and records the pauses."""
    state = {"now": 100.0, "slept": []}

    def sleep(seconds):
        state["slept"].append(round(seconds, 6))
        state["now"] += seconds

    monkeypatch.setattr(net.time, "monotonic", lambda: state["now"])
    monkeypatch.setattr(net.time, "sleep", sleep)
    return state


def test_polite_download(clock):
    url = "https://home.strw.leidenuniv.nl/~moldata/datafiles/co.dat"
    with net.polite_download(url, 0.5):  # first download from the host: no pause
        clock["now"] += 2.0  # the download takes 2 s
    assert clock["slept"] == []
    with net.polite_download(url.replace("co.dat", "hco+.dat"), 0.5):  # right after: waits 0.5 s
        pass
    assert clock["slept"] == [0.5]
    clock["now"] += 0.2
    with net.polite_download(url, 0.5):  # 0.2 s since the last one ended: waits the rest
        pass
    assert clock["slept"] == [0.5, 0.3]
    with net.polite_download("https://emaa.osug.fr/details/CO", 0.5):  # another host: no pause
        pass
    clock["now"] += 0.1
    with net.polite_download(url, 0.0):  # delay 0: never waits
        pass
    assert clock["slept"] == [0.5, 0.3]


def test_polite_download_records_failures(clock):
    """A failed download also counts: the next one still waits."""
    url = "https://home.strw.leidenuniv.nl/~moldata/datafiles/x.dat"
    with pytest.raises(OSError):
        with net.polite_download(url, 1.0):
            raise OSError("404")
    with net.polite_download(url, 1.0):
        pass
    assert clock["slept"] == [1.0]
