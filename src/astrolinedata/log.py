"""Logging and capturing of third-party output (HAPI banner, PyExoCross prints, wget).

This module defines the package :data:`logger`, :func:`setup_logging` for the
console output, and context managers that send the output of third-party code to a
log file (:func:`captured_output`) or suppress it (:func:`quiet_import`).
:func:`status_line` shows the progress of such code on the terminal.
"""

from __future__ import annotations

import contextlib
import io
import logging
import os
import shutil
import sys
import threading
import time
from collections.abc import Callable
from datetime import datetime
from pathlib import Path
from typing import Iterator

#: The ``"astrolinedata"`` logger used by all modules of the package.
logger = logging.getLogger("astrolinedata")


def setup_logging(verbose: bool = False) -> None:
    """Show astrolinedata log messages on stderr.

    Adds a stream handler (message text only) to :data:`logger`, once; repeated
    calls only change the level.

    Parameters
    ----------
    verbose : bool, optional
        Show DEBUG messages; otherwise INFO and above. Default: False.
    """
    if not any(getattr(h, "_astrolinedata", False) for h in logger.handlers):
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(message)s"))
        handler._astrolinedata = True  # type: ignore[attr-defined]
        logger.addHandler(handler)
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)


def new_log_path(log_dir: Path, tag: str) -> Path:
    """Return a time-stamped log-file path in a directory.

    The directory is not created.

    Parameters
    ----------
    log_dir : pathlib.Path
        Directory of the log file.
    tag : str
        Label added to the file name.

    Returns
    -------
    pathlib.Path
        ``log_dir / "<YYYYmmdd-HHMMSS>_<tag>.log"`` (local time).
    """
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    return log_dir / f"{stamp}_{tag}.log"


class _Sink(io.TextIOBase):
    """Stand-in for sys.stdout/sys.stderr while output is captured.

    Libraries sometimes keep a reference to the stream they saw (e.g. tqdm
    progress bars). After the capture ends, the sink is detached and silently
    drops such late writes instead of failing on a closed file.
    """

    def __init__(self, target):
        """Wrap the open text file ``target``."""
        super().__init__()
        self._target = target

    def detach_target(self) -> None:
        """Drop the target; later writes are discarded."""
        self._target = None

    @property
    def encoding(self):  # type: ignore[override]
        """Always ``"utf-8"``."""
        return "utf-8"

    def writable(self) -> bool:
        """Always True."""
        return True

    def isatty(self) -> bool:
        """Always False."""
        return False

    def write(self, text: str) -> int:
        """Write to the target if it is still open; return the length of ``text``."""
        if self._target is not None and not self._target.closed:
            self._target.write(text)
        return len(text)

    def flush(self) -> None:
        """Flush the target if it is still open."""
        if self._target is not None and not self._target.closed:
            self._target.flush()

    def fileno(self) -> int:
        """File descriptor of the target; ``io.UnsupportedOperation`` after detaching."""
        if self._target is not None and not self._target.closed:
            return self._target.fileno()
        raise io.UnsupportedOperation("fileno")


@contextlib.contextmanager
def captured_output(log_path: Path | None) -> Iterator[Path | None]:
    """Send everything written to stdout/stderr into a log file.

    Works on the Python level (``print``) and on the file-descriptor level
    (subprocesses such as wget). The log file is opened in append mode and its
    directory is created if necessary. Stdout and stderr are restored on exit.

    Parameters
    ----------
    log_path : pathlib.Path or None
        The log file. With None nothing is captured.

    Yields
    ------
    pathlib.Path or None
        ``log_path``.

    Notes
    -----
    If stdout/stderr have no real file descriptor (some notebook frontends), only
    the Python-level output is captured.
    """
    if log_path is None:
        yield None
        return
    log_path.parent.mkdir(parents=True, exist_ok=True)
    # line buffered: Python-level and file-descriptor-level output stay in order, and
    # status_line() sees each line when it is written
    with open(log_path, "a", encoding="utf-8", buffering=1) as fh:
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
    """Suppress Python-level stdout output, e.g. import-time banners.

    HAPI prints several lines on import. Only ``sys.stdout`` is redirected (to
    ``os.devnull``); stderr and file-descriptor-level output are not affected.

    Yields
    ------
    None
    """
    with open(os.devnull, "w") as devnull, contextlib.redirect_stdout(devnull):
        yield


def format_elapsed(seconds: float) -> str:
    """Elapsed time as ``m:ss`` (``h:mm:ss`` from one hour on).

    Parameters
    ----------
    seconds : float
        Elapsed time [s].

    Returns
    -------
    str
        E.g. ``"1:05"`` or ``"2:03:07"``.
    """
    s = int(seconds)
    h, rest = divmod(s, 3600)
    m, s = divmod(rest, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


@contextlib.contextmanager
def status_line(log_path: Path | None, parse: Callable[[str], str | None], interval: float = 0.5) -> Iterator[None]:
    """Show one status line on the terminal while third-party output goes to a log file.

    A background thread reads the new lines of ``log_path`` every ``interval``
    seconds, passes each line to ``parse`` and shows the elapsed time and the last
    status that ``parse`` returned, e.g. ``"  1:12  processing transitions 40%"``. The
    line is overwritten in place and deleted at the end. Nothing is shown if
    ``log_path`` is None (verbose mode) or stderr is not a terminal.

    Enter this context before :func:`captured_output`: it keeps its own copy of the
    terminal's file descriptor.

    Parameters
    ----------
    log_path : pathlib.Path or None
        The log file that :func:`captured_output` writes.
    parse : callable
        Takes one line of the log (without the newline) and returns a short status
        text, or None to keep the current status.
    interval : float, optional
        Update interval [s]. Default: 0.5.

    Yields
    ------
    None
    """
    fd = None
    if log_path is not None:
        try:
            fd = os.dup(sys.stderr.fileno())
        except (AttributeError, OSError, ValueError, io.UnsupportedOperation):
            fd = None
        if fd is not None and not os.isatty(fd):
            os.close(fd)
            fd = None
    if fd is None:
        yield
        return
    term = os.fdopen(fd, "w", encoding="utf-8", errors="replace")
    stop = threading.Event()
    start = time.monotonic()

    def run() -> None:
        status, pos, rest = "", 0, b""
        while not stop.wait(interval):
            try:
                with open(log_path, "rb") as fh:
                    fh.seek(pos)
                    data = fh.read()
                    pos = fh.tell()
            except OSError:
                data = b""
            *lines, rest = (rest + data).split(b"\n")
            for line in lines:
                new = parse(line.decode("utf-8", errors="replace").rstrip("\r"))
                if new:
                    status = new
            text = f"  {format_elapsed(time.monotonic() - start)}  {status}".rstrip()
            width = shutil.get_terminal_size().columns - 1
            try:
                term.write("\r\033[K" + text[:width])
                term.flush()
            except (OSError, ValueError):
                return

    thread = threading.Thread(target=run, name="astrolinedata-status", daemon=True)
    thread.start()
    try:
        yield
    finally:
        stop.set()
        thread.join()
        try:
            term.write("\r\033[K")
            term.flush()
        finally:
            term.close()
