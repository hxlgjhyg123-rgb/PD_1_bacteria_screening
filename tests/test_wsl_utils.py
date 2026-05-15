import subprocess
from pathlib import Path
import pytest
from scripts.utils.wsl_utils import to_wsl_path, wsl_run, check_wsl_tools


def test_to_wsl_path_basic():
    p = Path("D:/Desktop/foo/bar.pdb")
    assert to_wsl_path(p) == "/mnt/d/Desktop/foo/bar.pdb"


def test_to_wsl_path_lowercase_drive():
    p = Path("C:/Users/test/file.txt")
    assert to_wsl_path(p) == "/mnt/c/Users/test/file.txt"


def test_wsl_run_calls_wsl(monkeypatch):
    calls = []

    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, b"ok", b"")

    monkeypatch.setattr("subprocess.run", fake_run)
    wsl_run(["echo", "hello"])
    assert calls[0] == ["wsl", "-e", "echo", "hello"]


def test_check_wsl_tools_raises_if_missing(monkeypatch):
    def fake_run(cmd, **kwargs):
        return subprocess.CompletedProcess(cmd, 1, b"", b"not found")

    monkeypatch.setattr("subprocess.run", fake_run)
    with pytest.raises(RuntimeError, match="foldseek"):
        check_wsl_tools()
