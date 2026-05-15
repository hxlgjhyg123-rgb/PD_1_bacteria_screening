"""Build a local Foldseek database from downloaded PDB structure files."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run


def build_db(structures_dir: Path, db_dir: Path, threads: int = 16) -> Path:
    """Run `foldseek createdb` on all PDB files in structures_dir.

    Returns path to the database prefix (e.g., db_dir/candidates_db).
    """
    check_wsl_tools(["foldseek"])
    db_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = db_dir / "candidates_db"
    wsl_run([
        "foldseek", "createdb",
        to_wsl_path(structures_dir),
        to_wsl_path(db_prefix),
        "--threads", str(threads),
    ])
    print(f"Foldseek DB built: {db_prefix}")
    return db_prefix


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())["stage2"]
    build_db(
        structures_dir=Path(cfg["structures_dir"]),
        db_dir=Path(cfg["foldseek_db_dir"]),
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
