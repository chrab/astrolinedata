"""HTTP helpers: the pause between downloads, file downloads (no network needed)."""

import hashlib

import pytest
import requests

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


# ------------------------------------------------------------ download_file
class StreamResponse:
    """A streamed response: ``chunks`` of bytes, then optionally a connection error."""

    def __init__(self, chunks, status=200, fail=False):
        self.chunks, self.status, self.fail = chunks, status, fail

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def raise_for_status(self):
        if self.status >= 400:
            raise requests.HTTPError(f"{self.status} error")

    def iter_content(self, size):
        yield from self.chunks
        if self.fail:
            raise requests.ConnectionError("connection reset")


@pytest.fixture
def serve(monkeypatch):
    """Answer requests.get in net with the StreamResponse in ``state["response"]``."""
    state = {"response": None, "calls": []}

    def get(url, stream=False, timeout=None, headers=None):
        state["calls"].append((url, stream))
        return state["response"]

    monkeypatch.setattr(net.requests, "get", get)
    return state


def test_download_file(serve, tmp_path):
    data = [b"abc", b"defg"]
    serve["response"] = StreamResponse(data)
    dest = tmp_path / "sub" / "file.tar.gz"
    md5 = hashlib.md5(b"abcdefg").hexdigest()
    assert net.download_file("https://example.org/f", dest, size=7, md5=md5.upper()) == dest
    assert dest.read_bytes() == b"abcdefg" and serve["calls"] == [("https://example.org/f", True)]
    assert sorted(p.name for p in dest.parent.iterdir()) == ["file.tar.gz"]
    serve["response"] = StreamResponse(data)
    net.download_file("https://example.org/f", dest)  # no checks


@pytest.mark.parametrize("response, kwargs, message", [
    (StreamResponse([b"abc"]), {"size": 7}, "incomplete download .* 3 of 7 bytes"),
    (StreamResponse([b"abcdefg"]), {"size": 7, "md5": "0" * 32}, "wrong checksum"),
    (StreamResponse([b"abc"], fail=True), {}, "cannot fetch .*connection reset"),
    (StreamResponse([], status=404), {}, "cannot fetch .*404"),
])
def test_download_file_failures(serve, tmp_path, response, kwargs, message):
    serve["response"] = response
    dest = tmp_path / "file.tar.gz"
    with pytest.raises(net.DownloadError, match=message):
        net.download_file("https://example.org/f", dest, **kwargs)
    assert list(tmp_path.iterdir()) == []  # no .part file left, no target
