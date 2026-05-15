"""Run TM-align for precise structural similarity scoring of intersection candidates."""
from __future__ import annotations
import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

TM_SCORE_RX = re.compile(r"TM-score=\s+(\d+\.\d+)")


def parse_tmalign_output(stdout: str) -> tuple[float, float]:
    """Parse TM-align stdout. Returns (score_normalized_by_s1, score_normalized_by_s2)."""
    matches = TM_SCORE_RX.findall(stdout)
    if len(matches) < 2:
        raise ValueError(
            f"Expected 2 TM-score lines in TM-align output, got {len(matches)}"
        )
    return float(matches[0]), float(matches[1])


def select_tm_score(score_s1: float, score_s2: float) -> float:
    """Return max of both TM-score normalizations as the representative score."""
    return max(score_s1, score_s2)


def run_tmalign_pair(candidate_pdb: Path, reference_pdb: Path) -> tuple[float, float]:
    """Run TMalign and return (tm_score_by_candidate, tm_score_by_reference)."""
    check_wsl_tools(["TMalign"])
    result = wsl_run(
        ["TMalign", to_wsl_path(candidate_pdb), to_wsl_path(reference_pdb)],
        capture_output=True,
    )
    stdout = result.stdout.decode("utf-8", errors="replace")
    return parse_tmalign_output(stdout)


def _find_structure(target_id: str, structures_dir: Path) -> Path | None:
    """Return PDB path for a target_id, searching afdb/ then mgnify/."""
    base = target_id.split(".")[0]
    for subdir in ["afdb", "mgnify"]:
        candidates = list((structures_dir / subdir).glob(f"{base}*.pdb"))
        if candidates:
            return candidates[0]
    return None


def run_tmalign_batch(
    intersection_tsv: Path,
    structures_dir: Path,
    refs_dir: Path,
    out_tsv: Path,
    tmalign_min: float,
) -> pd.DataFrame:
    """Score all intersection candidates with TM-align vs full and IgV references."""
    df = pd.read_csv(intersection_tsv, sep="\t")
    full_ref = refs_dir / "PDL1_full.pdb"
    igv_ref = refs_dir / "PDL1_IgV.pdb"

    rows = []
    for _, row in df.iterrows():
        tid = row["target_id"]
        pdb_path = _find_structure(tid, structures_dir)
        if pdb_path is None:
            print(f"  [SKIP] structure not found for {tid}")
            continue

        try:
            s1_full, s2_full = run_tmalign_pair(pdb_path, full_ref)
            s1_igv, s2_igv = run_tmalign_pair(pdb_path, igv_ref)
        except Exception as e:
            print(f"  [ERROR] TM-align failed for {tid}: {e}")
            continue

        tm_full = select_tm_score(s1_full, s2_full)
        tm_igv = select_tm_score(s1_igv, s2_igv)
        if tm_full < tmalign_min:
            print(f"  [FAIL] {tid}: TM-score(full)={tm_full:.3f} < {tmalign_min}")
            continue

        new_row = {
            "target_id": tid,
            "tm_score_full": round(tm_full, 4),
            "tm_score_igv": round(tm_igv, 4),
        }
        for col in row.index:
            if col.startswith("fs_prob_"):
                new_row[col] = row[col]
        rows.append(new_row)
        print(f"  [PASS] {tid}: TM-score(full)={tm_full:.3f}, TM-score(IgV)={tm_igv:.3f}")

    out_df = pd.DataFrame(rows)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)
    print(f"TM-align survivors: {len(out_df)} -> {out_tsv}")
    return out_df


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    run_tmalign_batch(
        intersection_tsv=Path(s2["foldseek_hits_dir"]) / "intersection.tsv",
        structures_dir=Path(s2["structures_dir"]),
        refs_dir=Path(cfg["paths"]["refs_dir"]),
        out_tsv=Path(s2["tmalign_dir"]) / "tmalign_scores.tsv",
        tmalign_min=s2["tmalign_min"],
    )


if __name__ == "__main__":
    main()
