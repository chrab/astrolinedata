"""Small HTTP helpers with a simple file cache."""

from __future__ import annotations

import time
from pathlib import Path

import requests

from ._version import __version__
from .log import logger

USER_AGENT = f"astrolinedata/{__version__}"
TIMEOUT = 60


class DownloadError(RuntimeError):
    """A remote resource could not be fetched."""


def get_text(url: str, timeout: float = TIMEOUT) -> str:
    """GET ``url`` and return the body as text."""
    try:
        resp = requests.get(url, timeout=timeout, headers={"User-Agent": USER_AGENT})
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise DownloadError(f"cannot fetch {url}: {exc}") from exc
    resp.encoding = resp.encoding or "utf-8"
    return resp.text


def get_json(url: str, timeout: float = TIMEOUT):
    try:
        resp = requests.get(url, timeout=timeout, headers={"User-Agent": USER_AGENT})
        resp.raise_for_status()
        return resp.json()
    except (requests.RequestException, ValueError) as exc:
        raise DownloadError(f"cannot fetch JSON from {url}: {exc}") from exc


def cached_text(url: str, path: Path, max_age_days: float, refresh: bool = False) -> str:
    """Return the text at ``url``, using ``path`` as a cache.

    The cache is used while it is younger than ``max_age_days`` (unless
    ``refresh``). If fetching fails, a stale cache is used with a warning.
    """
    if path.is_file() and not refresh:
        age_days = (time.time() - path.stat().st_mtime) / 86400.0
        if age_days <= max_age_days:
            return path.read_text(encoding="utf-8")
    try:
        text = get_text(url)
    except DownloadError as exc:
        if path.is_file():
            logger.warning("%s; using cached copy %s", exc, path)
            return path.read_text(encoding="utf-8")
        raise
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)
    return text
