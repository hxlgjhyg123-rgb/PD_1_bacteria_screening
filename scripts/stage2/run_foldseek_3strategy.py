"""Run 3-strategy Foldseek searches and compute 3-of-3 intersection."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

FOLDSEEK_COLUMNS = "query,target,prob,fident,alnlen,evalue"
_COLS = ["query", "target", "prob", "fident", "alnlen", "evalue"]


def run_foldseek_search(
    query_pdb: Path,
    db_prefix: Path,
    out_tsv: Path,
    threads: int = 16,
    sensitivity: float = 9.5,
) -> None:
    """Run `foldseek easy-search` query vs candidates_db."""
    check_wsl_tools(["foldseek"])
    tmp_dir = out_tsv.parent / "tmp_foldseek"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "foldseek", "easy-search",
        to_wsl_path(query_pdb),
        to_wsl_path(db_prefix),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--format-output", FOLDSEEK_COLUMNS,
        "--alignment-type", "2",
        "-e", "1000",
        "-s", str(sensitivity),
        "--max-seqs", "10000",
        "--threads", str(threads),
    ])


def parse_hits_tsv(
    hits_tsv: Path,
    prob_min: float = 0.5,
    return_prob: bool = False,
) -> set[str] | tuple[set[str], dict[str, float]]:
    """Parse Foldseek output TSV (no header). Return set of target IDs passing prob_min.

    If return_prob=True, also return {target_id: best_prob} mapping.
    """
    df = pd.read_csv(hits_tsv, sep="\t", header=None, names=_COLS)
    passing = df[df["prob"] >= prob_min]
    ids = set(passing["target"].tolist())
    if not return_prob:
        return ids
    prob_map = (
        passing.groupby("target")["prob"].max().to_dict()
    )
    return ids, prob_map


def compute_intersection(
    full: set[str],
    igv: set[str],
    interface: set[str],
    mode: str = "3of3",
) -> set[str]:
    """Return candidates passing the intersection criterion.

    mode='3of3': must be in all three sets.
    mode='2of3': must be in at least two of the three sets.
    """
    if mode == "3of3":
        return full & igv & interface
    if mode == "2of3":
        return (full & igv) | (full & interface) | (igv & interface)
    raise ValueError(f"Unknown intersection mode: {mode!r}")


def run_3strategy(
    refs_dir: Path,
    db_prefix: Path,
    hits_dir: Path,
    prob_min: float,
    mode: str,
    threads: int,
) -> tuple[set[str], dict[str, dict[str, float]]]:
    """Run all 3 queries and return (intersection_set, {target: {strategy: prob}})."""
    queries = {
        "full": refs_dir / "PDL1_full.pdb",
        "IgV": refs_dir / "PDL1_IgV.pdb",
        "interface": refs_dir / "PDL1_interface.pdb",
    }
    hits_dir.mkdir(parents=True, exist_ok=True)
    prob_maps: dict[str, dict[str, float]] = {}
    hit_sets: dict[str, set[str]] = {}

    for strategy, query_pdb in queries.items():
        out_tsv = hits_dir / f"hits_{strategy}.tsv"
        print(f"  [{strategy}] running Foldseek search...")
        run_foldseek_search(query_pdb, db_prefix, out_tsv, threads=threads)
        ids, prob_map = parse_hits_tsv(out_tsv, prob_min=prob_min, return_prob=True)
        hit_sets[strategy] = ids
        for tid, prob in prob_map.items():
            prob_maps.setdefault(tid, {})[strategy] = prob
        print(f"  [{strategy}] {len(ids)} hits with prob >= {prob_min}")

    intersection = compute_intersection(
        hit_sets["full"], hit_sets["IgV"], hit_sets["interface"], mode=mode
    )
    print(f"  {mode} intersection: {len(intersection)} candidates")

    rows = []
    for tid in intersection:
        row = {"target_id": tid}
        row.update({
            f"fs_prob_{s}": prob_maps.get(tid, {}).get(s, float("nan"))
            for s in ["full", "IgV", "interface"]
        })
        rows.append(row)
    out_df = pd.DataFrame(rows)
    out_path = hits_dir / "intersection.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"  Intersection saved: {out_path}")
    return intersection, prob_maps


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    run_3strategy(
        refs_dir=Path(cfg["paths"]["refs_dir"]),
        db_prefix=Path(s2["foldseek_db_dir"]) / "candidates_db",
        hits_dir=Path(s2["foldseek_hits_dir"]),
        prob_min=s2["foldseek_prob_min"],
        mode=s2["intersection_mode"],
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
