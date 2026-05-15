"""Cross-platform subprocess wrapper.

Originally written when the project lived on Windows and shelled out to WSL2 for
Foldseek/TM-align/MMseqs2 binaries. After migrating the project tree natively
into WSL (2026-05-15), the wrapper auto-detects the platform: on Linux it runs
commands directly, on Windows it keeps the `wsl -e` shim and the
Windows->/mnt/<drive> path conversion.
"""
from __future__ import annotations
import platform
import shutil
import subprocess
from pathlib import Path


_IS_LINUX = platform.system() == "Linux"


def to_wsl_path(host_path: Path | str) -> str:
    """Convert a host path to the form the underlying tool expects.

    - On Linux: return resolved POSIX path unchanged.
    - On Windows: convert `D:\\foo\\bar` → `/mnt/d/foo/bar` for WSL consumption.
    """
    p = Path(host_path).resolve()
    if _IS_LINUX:
        return p.as_posix()
    drive = p.drive.rstrip(":").lower()
    rest = p.relative_to(p.anchor).as_posix()
    return f"/mnt/{drive}/{rest}"


def wsl_run(
    cmd: list[str],
    *,
    check: bool = True,
    capture_output: bool = False,
    timeout: int | None = None,
    **kwargs,
) -> subprocess.CompletedProcess:
    """Run a command, transparently routing through WSL on Windows."""
    full_cmd = cmd if _IS_LINUX else ["wsl", "-e"] + cmd
    return subprocess.run(
        full_cmd,
        check=check,
        capture_output=capture_output,
        timeout=timeout,
        **kwargs,
    )


def check_wsl_tools(tools: list[str] | None = None) -> None:
    """Raise RuntimeError if any required tool is missing."""
    if tools is None:
        tools = ["foldseek", "TMalign", "mmseqs"]
    for tool in tools:
        if _IS_LINUX:
            found = shutil.which(tool) is not None
        else:
            result = subprocess.run(
                ["wsl", "-e", "which", tool],
                capture_output=True,
            )
            found = result.returncode == 0
        if not found:
            raise RuntimeError(
                f"{tool} not found on PATH. Install it first.\n"
                "See PREREQUISITE section of the Stage 2 implementation plan."
            )
