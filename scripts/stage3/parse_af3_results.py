"""Parse AF3 web server result ZIPs into a TSV ready for cross_validation merge.

AF3 server ZIP layout (typical):
  fold_<job_name>/
    fold_<job_name>_summary_confidences.json   # top-level: iptm, ptm, ranking_score, chain_pair_iptm
    fold_<job_name>_model_0.cif                # rank 0 model (best)
    ...
    fold_<job_name>_confidences.json           # per-residue data (not parsed here)

Usage:
  # 1) Drop downloaded ZIPs into results/stage3/af3_web/downloads/
  # 2) Run:
  python scripts/stage3/parse_af3_results.py

Output: results/stage3/af3_web/af3_scores.tsv with columns:
  target_id, af3_iptm, af3_ptm, af3_ab_iptm, af3_rank, af3_has_clash, af3_n_models
"""
from __future__ import annotations
import argparse
import json
import re
import zipfile
from pathlib import Path

import pandas as pd


def parse_zip(zip_path: Path) -> dict | None:
    """Read AF3 ZIP and extract top-level confidence scores.

    Tries multiple JSON path patterns since AF3 server filenames evolve.
    Returns dict with af3_* keys, or None if no parseable summary found.
    """
    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
        # Find the summary JSON (top-level, not per-model)
        summary_candidates = [
            n for n in names
            if "summary_confidences" in n
            and not re.search(r"summary_confidences_\d+", n)
            and n.endswith(".json")
        ]
        if not summary_candidates:
            # Try alternate naming
            summary_candidates = [
                n for n in names
                if n.endswith("summary_confidences.json") or n.endswith("confidences.json")
            ]
        if not summary_candidates:
            return None
        with zf.open(summary_candidates[0]) as f:
            data = json.load(f)

        # Count model CIFs
        n_models = sum(1 for n in names
                       if re.search(r"_model_\d+\.cif$", n))

        return {
            "iptm": float(data.get("iptm", 0.0)),
            "ptm": float(data.get("ptm", 0.0)),
            "ranking_score": float(data.get("ranking_score", 0.0)),
            "has_clash": float(data.get("has_clash", 0.0)),
            "chain_pair_iptm": data.get("chain_pair_iptm", []),
            "fraction_disordered": float(data.get("fraction_disordered", 0.0)),
            "n_models": n_models,
        }


def extract_target_id(zip_name: str) -> str:
    """Get target_id from AF3 zip name like 'fold_pdl1mimicry_mgyp000942814824.zip'."""
    base = Path(zip_name).stem
    # Strip prefix 'fold_' and 'pdl1mimicry_'
    m = re.search(r"pdl1mimicry[_-](.+?)(?:_seed.*)?$", base, re.IGNORECASE)
    if m:
        # Try to match canonical case of original ID
        cand = m.group(1).upper()
        # Try MGYP pattern
        if cand.startswith("MGYP"):
            return cand
        # AFDB pattern
        if cand.startswith("AF-"):
            return cand
        return cand
    return base


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--downloads-dir", default="results/stage3/af3_web/downloads")
    p.add_argument("--out-tsv", default="results/stage3/af3_web/af3_scores.tsv")
    p.add_argument("--known-ids",
                   default="results/stage3/chai1_batch/top25.tsv",
                   help="TSV with target_id column for canonical-case lookup")
    args = p.parse_args()

    downloads = Path(args.downloads_dir)
    if not downloads.exists():
        print(f"[ERR] No downloads dir at {downloads}")
        print(f"  Create it and drop AF3 result ZIPs there, then re-run.")
        return

    known_ids = set()
    if Path(args.known_ids).exists():
        df = pd.read_csv(args.known_ids, sep="\t")
        known_ids = set(df["target_id"])

    zips = sorted(downloads.glob("*.zip"))
    if not zips:
        print(f"[ERR] No *.zip files in {downloads}")
        return

    rows = []
    for z in zips:
        raw_id = extract_target_id(z.name)
        # Match to canonical ID case-insensitively
        canonical = raw_id
        for kid in known_ids:
            if kid.upper() == raw_id.upper():
                canonical = kid
                break
        info = parse_zip(z)
        if info is None:
            print(f"  [SKIP] {z.name}: no summary_confidences.json")
            continue
        # Chain A-B iptm: chain_pair_iptm[0][1] for 2-chain complex
        cpi = info["chain_pair_iptm"]
        ab_iptm = float(cpi[0][1]) if (len(cpi) >= 2 and len(cpi[0]) >= 2) else info["iptm"]
        rows.append({
            "target_id": canonical,
            "af3_iptm": info["iptm"],
            "af3_ptm": info["ptm"],
            "af3_ab_iptm": ab_iptm,
            "af3_rank": info["ranking_score"],
            "af3_has_clash": info["has_clash"],
            "af3_n_models": info["n_models"],
        })
        print(f"  [OK] {canonical}: iptm={info['iptm']:.3f} "
              f"ptm={info['ptm']:.3f} ab_iptm={ab_iptm:.3f} "
              f"rank={info['ranking_score']:.3f}")

    if not rows:
        print("[ERR] No usable ZIPs parsed")
        return

    out_df = pd.DataFrame(rows)
    Path(args.out_tsv).parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Wrote {args.out_tsv} with {len(out_df)} rows")
    print("  Run consolidate_validation.py to merge into cross_validation.tsv")


if __name__ == "__main__":
    main()
