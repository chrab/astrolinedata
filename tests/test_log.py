import os
import subprocess
import sys

from astrolinedata.log import captured_output


def test_captured_output_python_and_subprocess(tmp_path):
    log = tmp_path / "x.log"
    with captured_output(log):
        print("from python")
        subprocess.run([sys.executable, "-c", "print('from subprocess')"], check=True)
    text = log.read_text()
    assert "from python" in text and "from subprocess" in text


def test_stale_stream_reference_does_not_fail(tmp_path):
    """Libraries may keep the stream they saw (e.g. tqdm); late writes must not raise."""
    with captured_output(tmp_path / "a.log"):
        kept = sys.stdout
    kept.write("late write\n")  # used to raise "I/O operation on closed file"
    kept.flush()
    with captured_output(tmp_path / "b.log"):
        print("second block")
    assert "second block" in (tmp_path / "b.log").read_text()
    assert "late write" not in (tmp_path / "a.log").read_text()


def test_no_capture_when_path_is_none():
    with captured_output(None) as path:
        assert path is None
    assert os.get_inheritable(1) in (True, False)  # fd 1 untouched and still valid


def test_format_elapsed():
    from astrolinedata.log import format_elapsed

    assert format_elapsed(0) == "0:00"
    assert format_elapsed(65.9) == "1:05"
    assert format_elapsed(7387) == "2:03:07"


def _parse_test_line(line: str) -> str | None:
    return line.removeprefix("step ") if line.startswith("step ") else None


def test_status_line_on_a_terminal(tmp_path, monkeypatch):
    """The last status from the log is shown on the terminal and deleted at the end."""
    import os
    import pty
    import time

    from astrolinedata.log import status_line

    master, slave = pty.openpty()
    term = os.fdopen(slave, "w")
    monkeypatch.setattr("sys.stderr", term)
    log = tmp_path / "x.log"
    log.write_text("")
    with status_line(log, _parse_test_line, interval=0.02):
        with open(log, "a", buffering=1) as fh:
            fh.write("noise\nstep one\n")
            time.sleep(0.15)
            fh.write("step two 40%\nnoise\nstep thr")  # the last line is not complete yet
            time.sleep(0.15)
    term.close()
    out = b""
    while True:
        try:
            chunk = os.read(master, 4096)
        except OSError:
            break
        if not chunk:
            break
        out += chunk
    os.close(master)
    text = out.decode()
    assert "0:00  one" in text and "0:00  two 40%" in text
    assert "thr" not in text  # incomplete line ignored
    assert text.endswith("\r\x1b[K")  # line deleted at the end


def test_status_line_without_terminal(tmp_path, monkeypatch, capsys):
    """Nothing is shown if stderr is not a terminal or there is no log (verbose mode)."""
    from astrolinedata.log import status_line

    log = tmp_path / "x.log"
    log.write_text("step one\n")
    for path in (log, None):
        with status_line(path, _parse_test_line, interval=0.01):
            pass
    assert capsys.readouterr().err == ""
