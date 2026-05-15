"""WSL2 subprocess wrapper and Windows<->WSL path utilities."""
from __future__ import annotations
import subprocess
from pathlib import Path


def to_wsl_path(windows_path: Path | str) -> str:
    """Convert Windows path (D:\\foo\\bar) to WSL path (/mnt/d/foo/bar)."""
    p = Path(windows_path).resolve()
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
    """Run a command inside WSL2 via `wsl -e`."""
    return subprocess.run(
        ["wsl", "-e"] + cmd,
        check=check,
        capture_output=capture_output,
        timeout=timeout,
        **kwargs,
    )


def check_wsl_tools(tools: list[str] | None = None) -> None:
    """Raise RuntimeError if WSL or any required tool is missing."""
    if tools is None:
        tools = ["foldseek", "TMalign", "mmseqs"]
    for tool in tools:
        result = subprocess.run(
            ["wsl", "-e", "which", tool],
            capture_output=True,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"{tool} not found in WSL. Install it first.\n"
                "See PREREQUISITE section of the Stage 2 implementation plan."
            )
