"""Logging and capturing of third-party output (HAPI banner, PyExoCross prints, wget)."""

from __future__ import annotations

import contextlib
import io
import logging
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Iterator

logger = logging.getLogger("astrolinedata")


def setup_logging(verbose: bool = False) -> None:
    """Show astrolinedata messages on stderr (INFO, or DEBUG when verbose)."""
    if not any(getattr(h, "_astrolinedata", False) for h in logger.handlers):
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(message)s"))
        handler._astrolinedata = True  # type: ignore[attr-defined]
        logger.addHandler(handler)
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)


def new_log_path(log_dir: Path, tag: str) -> Path:
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    return log_dir / f"{stamp}_{tag}.log"


class _Sink(io.TextIOBase):
    """Stand-in for sys.stdout/sys.stderr while output is captured.

    Libraries sometimes keep a reference to the stream they saw (e.g. tqdm
    progress bars). After the capture ends, the sink is detached and silently
    drops such late writes instead of failing on a closed file.
    """

    def __init__(self, target):
        super().__init__()
        self._target = target

    def detach_target(self) -> None:
        self._target = None

    @property
    def encoding(self):  # type: ignore[override]
        return "utf-8"

    def writable(self) -> bool:
        return True

    def isatty(self) -> bool:
        return False

    def write(self, text: str) -> int:
        if self._target is not None and not self._target.closed:
            self._target.write(text)
        return len(text)

    def flush(self) -> None:
        if self._target is not None and not self._target.closed:
            self._target.flush()

    def fileno(self) -> int:
        if self._target is not None and not self._target.closed:
            return self._target.fileno()
        raise io.UnsupportedOperation("fileno")


@contextlib.contextmanager
def captured_output(log_path: Path | None) -> Iterator[Path | None]:
    """Send everything written to stdout/stderr into ``log_path``.

    Works on the Python level (``print``) and on the file-descriptor level
    (subprocesses such as wget). With ``log_path=None`` nothing is captured.
    """
    if log_path is None:
        yield None
        return
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "a", encoding="utf-8") as fh:
        sys.stdout.flush()
        sys.stderr.flush()
        sink = _Sink(fh)
        saved = []
        try:
            for fd in (1, 2):
                try:
                    saved.append((fd, os.dup(fd)))
                    os.dup2(fh.fileno(), fd)
                except OSError:  # no real file descriptor (some notebook frontends)
                    pass
            with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
                yield log_path
        finally:
            sink.flush()
            sink.detach_target()
            for fd, copy in saved:
                os.dup2(copy, fd)
                os.close(copy)


@contextlib.contextmanager
def quiet_import() -> Iterator[None]:
    """Suppress import-time banners (HAPI prints several lines on import)."""
    with open(os.devnull, "w") as devnull, contextlib.redirect_stdout(devnull):
        yield
