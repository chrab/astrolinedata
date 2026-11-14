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
