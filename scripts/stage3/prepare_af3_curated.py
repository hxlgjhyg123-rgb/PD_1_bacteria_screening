"""Generate AF3 curated batch — only candidates that pass the eukaryote filter.

Inputs from cross_validation.tsv:
  * curated_keep = True (drops 3 EUK contam)
  * Sorts by Chai ipTM desc

Outputs:
  results/stage3/af3_web/_batch_curated.json   (priority candidates only)
  results/stage3/af3_web/_CURATED_PRIORITY.md  (priority + reasoning per ID)
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path

import pandas as pd

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cross-val", default="results/stage3/cross_validation.tsv")
    p.add_argument("--per-job-dir", default="results/stage3/af3_web")
    p.add_argument("--out-batch", default="results/stage3/af3_web/_batch_curated.json")
    p.add_argument("--top-n", type=int, default=10,
                   help="Take top N from curated pool (default 10)")
    args = p.parse_args()

    df = pd.read_csv(args.cross_val, sep="\t")
    df = df[df["curated_keep"] == True].sort_values(
        ["origin", "chai_iptm"],
        ascending=[True, False],  # afdb_bacterial first, then by ipTM
    )

    per_job_dir = Path(args.per_job_dir)
    jobs = []
    rows = []
    for _, r in df.head(args.top_n).iterrows():
        tid = r["target_id"]
        per_job_path = per_job_dir / f"{tid}.json"
        if not per_job_path.exists():
            print(f"  [SKIP] {tid}: missing {per_job_path}")
            continue
        with open(per_job_path) as f:
            job = json.load(f)
        jobs.append(job)
        rows.append({
            "target_id": tid,
            "chai_iptm": r["chai_iptm"],
            "boltz_iptm": r.get("boltz_iptm", ""),
            "origin": r["origin"],
            "blast_org": r.get("blast_organism", ""),
            "afdb_org": r.get("afdb_organism", ""),
            "afdb_phylum": r.get("afdb_phylum", ""),
        })

    Path(args.out_batch).write_text(json.dumps(jobs, indent=2))
    print(f"[DONE] Wrote {args.out_batch} with {len(jobs)} jobs")

    instr = Path(args.per_job_dir) / "_CURATED_PRIORITY.md"
    md = ["# AF3 Curated Priority List\n",
          "Filter: `curated_keep=True` (eukaryote-contamination removed).\n",
          "PD-1 chain B = UniProt Q15116 residues 34-150, "
          f"{len(PD1_ECD_SEQ)} aa (same as Chai-1 / Boltz-2).\n",
          "## Priority order\n",
          "| # | target_id | Chai ipTM | Boltz ipTM | Origin | Organism | Phylum |",
          "|---|---|---|---|---|---|---|"]
    for i, row in enumerate(rows, 1):
        org = row['blast_org'] or row['afdb_org'] or '—'
        b = row['boltz_iptm']
        b_str = f"{b:.3f}" if isinstance(b, float) and not pd.isna(b) else "—"
        md.append(f"| {i} | {row['target_id']} | "
                  f"{row['chai_iptm']:.3f} | {b_str} | "
                  f"{row['origin']} | {org} | {row['afdb_phylum'] or '—'} |")
    md.append("\n## Upload steps")
    md.append("1. Open https://alphafoldserver.com (Google account required)")
    md.append("2. Click **New job** → **Continue from JSON**")
    md.append("3. Upload `_batch_curated.json` from this dir (one click submits "
              f"all {len(jobs)} jobs)")
    md.append("4. AF3 enqueues jobs in parallel; ~10-30 min each on free tier")
    md.append("5. Daily quota: 30 jobs/day free; this batch uses "
              f"{len(jobs)}/30 → safe")
    md.append("\n## When done")
    md.append("Download each job's ZIP (button per result). Place ZIPs in "
              "`results/stage3/af3_web/downloads/` then run:")
    md.append("```bash")
    md.append("python scripts/stage3/parse_af3_results.py")
    md.append("```")
    md.append("Will produce `results/stage3/af3_web/af3_scores.tsv` ready to "
              "merge into `cross_validation.tsv`.")
    instr.write_text("\n".join(md))
    print(f"[DONE] Wrote {instr}")


if __name__ == "__main__":
    main()
