"""Foldseek-Multimer soft prefilter: score each (candidate, PD-1) putative
complex against 4ZQK_complex.pdb. Soft signal only - no candidates removed.
"""
from __future__ import annotations
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools


def make_paired_pdb(candidate_pdb: Path, pd1_pdb: Path, out_pdb: Path) -> None:
    """Concatenate candidate (chain A relabel) + PD-1 (chain B relabel) into one PDB."""
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    with out_pdb.open("w") as fout:
        for line in candidate_pdb.read_text(errors="replace").splitlines():
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                line = line[:21] + "A" + line[22:]
                fout.write(line + "\n")
        fout.write("TER\n")
        for line in pd1_pdb.read_text(errors="replace").splitlines():
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                line = line[:21] + "B" + line[22:]
                fout.write(line + "\n")
        fout.write("TER\nEND\n")


def find_candidate_pdb(target_id: str, structures_dir: Path) -> Path | None:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return cands[0]
    return None


def run_foldseek_multimer(
    pool_tsv: Path,
    structures_dir: Path,
    pd1_pdb: Path,
    complex_query_pdb: Path,
    out_tsv: Path,
    tmp_dir: Path,
    threads: int = 16,
) -> pd.DataFrame:
    check_wsl_tools(["foldseek"])
    df = pd.read_csv(pool_tsv, sep="\t")
    paired_dir = tmp_dir / "pairs"
    paired_dir.mkdir(parents=True, exist_ok=True)
    print(f"  Building {len(df)} (candidate+PD-1) pair PDBs...")
    n_built = 0
    for tid in df["target_id"]:
        cand = find_candidate_pdb(tid, structures_dir)
        if cand is None:
            continue
        make_paired_pdb(cand, pd1_pdb, paired_dir / f"{tid}.pdb")
        n_built += 1
    print(f"  {n_built} pair PDBs built")

    raw_tsv = tmp_dir / "raw_hits.tsv"
    cmd = [
        "foldseek", "easy-multimersearch",
        str(complex_query_pdb),
        str(paired_dir),
        str(raw_tsv),
        str(tmp_dir / "fs_tmp"),
        "--threads", str(threads),
        "--format-output", "query,target,prob,fident,alnlen,evalue,qtmscore",
        "-e", "10",
    ]
    print(f"  Running: foldseek easy-multimersearch (1-5 min)")
    subprocess.run(cmd, check=True)

    cols = ["query", "target", "prob", "fident", "alnlen", "evalue", "qtmscore"]
    if not raw_tsv.exists() or raw_tsv.stat().st_size == 0:
        print(f"  [WARN] Foldseek-Multimer returned no hits")
        result = pd.DataFrame(columns=["target_id", "fm_prob", "fm_qtmscore"])
    else:
        raw = pd.read_csv(raw_tsv, sep="\t", header=None, names=cols)
        # easy-multimersearch returns per-chain hits with `_A` / `_B` suffix on target.
        # Strip both .pdb extension and trailing chain suffix to recover base candidate id.
        raw["target_id"] = (
            raw["target"]
            .str.replace(r"\.pdb$", "", regex=True)
            .str.replace(r"_[AB]$", "", regex=True)
        )
        # PD-1 self-match (chain B<->B) trivially scores ~1.0; the meaningful signal
        # is the candidate (chain A) vs PD-L1 (4ZQK chain A) match. Take max prob per
        # candidate as the soft signal.
        best = raw.sort_values("prob", ascending=False).drop_duplicates(
            subset="target_id", keep="first"
        )
        result = best[["target_id", "prob", "qtmscore"]].rename(
            columns={"prob": "fm_prob", "qtmscore": "fm_qtmscore"}
        )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out_tsv, sep="\t", index=False)
    print(f"  Saved {len(result)} prefilter rows -> {out_tsv}")
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s3 = cfg["stage3"]
    s2 = cfg["stage2"]
    with tempfile.TemporaryDirectory(prefix="fm_") as td:
        run_foldseek_multimer(
            pool_tsv=Path(s3["input_pool"]),
            structures_dir=Path(s2["structures_dir"]),
            pd1_pdb=Path(s3["pd1_ref_pdb"]),
            complex_query_pdb=Path(s3["pdl1_complex_pdb"]),
            out_tsv=Path(s3["foldseek_multimer_dir"]) / "prefilter.tsv",
            tmp_dir=Path(td),
            threads=args.threads,
        )


if __name__ == "__main__":
    main()
