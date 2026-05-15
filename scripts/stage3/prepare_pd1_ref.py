"""Prepare PD-1 ECD reference structure from AFDB AF-Q15116-F1 (residues 34-150)
and download 4ZQK complex (PD-L1:PD-1 holo structure).
"""
from __future__ import annotations
import argparse
import sys
import urllib.request
from pathlib import Path

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.pdb_io import truncate_pdb_to_range

AFDB_URL = "https://alphafold.ebi.ac.uk/files/AF-Q15116-F1-model_v6.pdb"
RCSB_4ZQK_URL = "https://files.rcsb.org/download/4ZQK.pdb"


def download(url: str, dst: Path, expected_min_size: int = 1000) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    print(f"  Downloading {url}")
    urllib.request.urlretrieve(url, dst)
    sz = dst.stat().st_size
    if sz < expected_min_size:
        raise RuntimeError(f"Download too small ({sz} B): {url}")
    print(f"  OK: {sz} bytes -> {dst}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--refs-dir", default="data/refs")
    p.add_argument("--res-start", type=int, default=34)
    p.add_argument("--res-end", type=int, default=150)
    args = p.parse_args()
    refs = Path(args.refs_dir)

    # 1. Full PD-1 AFDB
    pd1_full = refs / "AF-Q15116-F1.pdb"
    if not pd1_full.exists():
        download(AFDB_URL, pd1_full)
    else:
        print(f"  Skipping (exists): {pd1_full}")

    # 2. Truncate to ECD
    pd1_ecd = refs / "PD1_ECD.pdb"
    n = truncate_pdb_to_range(pd1_full, pd1_ecd, chain="A",
                              res_start=args.res_start, res_end=args.res_end)
    print(f"  PD1 ECD ({args.res_start}-{args.res_end}): {n} atoms -> {pd1_ecd}")
    if n < 700:  # ~117 residues × ~6-8 atoms each
        raise RuntimeError(f"PD1 ECD too few atoms ({n}); check residue range")

    # 3. 4ZQK complex
    p4zqk = refs / "4ZQK_complex.pdb"
    if not p4zqk.exists():
        download(RCSB_4ZQK_URL, p4zqk, expected_min_size=50000)
    else:
        print(f"  Skipping (exists): {p4zqk}")

    print("\n[DONE] PD-1 ECD + 4ZQK refs ready.")


if __name__ == "__main__":
    main()
