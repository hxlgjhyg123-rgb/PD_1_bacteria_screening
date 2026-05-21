"""Generate AF3 web server input JSONs for top N candidates.

The AlphaFold Server (alphafoldserver.com) accepts JSON job specs. One file
per candidate, dropped in results/stage3/af3_web/. User uploads each via
"Continue from JSON" on the web UI (paid: ~$5 quota or free tier).

JSON schema reference (AF3 server v1):
  {"name": "...", "modelSeeds": [1], "sequences": [
      {"proteinChain": {"sequence": "...", "count": 1}},
      ...
  ], "dialect": "alphafoldserver", "version": 1}

Outputs:
  results/stage3/af3_web/<target_id>.json (single jobs)
  results/stage3/af3_web/_batch.json (multi-job, AF3 server accepts arrays)
  results/stage3/af3_web/_UPLOAD_INSTRUCTIONS.md
"""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.pdb_io import extract_chain_residues

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return "".join(r[1] for r in extract_chain_residues(cands[0], chain="A"))
    raise FileNotFoundError(f"No PDB for {target_id}")


def make_job(target_id: str, cand_seq: str) -> dict:
    return {
        "name": f"PDL1mimicry_{target_id}",
        "modelSeeds": [1],
        "sequences": [
            {"proteinChain": {"sequence": cand_seq, "count": 1}},
            {"proteinChain": {"sequence": PD1_ECD_SEQ, "count": 1}},
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--top-tsv", default="results/stage3/chai1_batch/top25.tsv")
    p.add_argument("--structures-dir", default="data/structures")
    p.add_argument("--out-dir", default="results/stage3/af3_web")
    args = p.parse_args()

    top = pd.read_csv(args.top_tsv, sep="\t")
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    structures_dir = Path(args.structures_dir)

    jobs = []
    for tid in top["target_id"]:
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        job = make_job(tid, seq)
        (out_dir / f"{tid}.json").write_text(json.dumps(job, indent=2))
        jobs.append(job)
        print(f"  [OK] {tid} ({len(seq)} aa)")

    batch_path = out_dir / "_batch.json"
    batch_path.write_text(json.dumps(jobs, indent=2))

    instr = out_dir / "_UPLOAD_INSTRUCTIONS.md"
    instr.write_text(f"""# AF3 Web Upload — Top {len(jobs)} Candidates

## Quick path (batch upload, recommended)
1. Open https://alphafoldserver.com
2. Click **New job** -> **Continue from JSON**
3. Drag-drop `_batch.json` (contains all {len(jobs)} jobs as an array)
4. AF3 enqueues all jobs in parallel; ~10-30 min each, queue may take hours
5. Daily quota: 30 jobs/day for free tier; if exhausted, batch_split.sh below

## Single-job path (manual)
For each `<MGYP>.json` file in this dir:
1. AF3 -> New job -> Continue from JSON -> drop file
2. Submit

## Inputs
- Chain A: candidate sequence (extracted from data/structures/{{afdb,mgnify}}/<id>.pdb chain A)
- Chain B: PD-1 ECD (Q15116 residues 34-150, {len(PD1_ECD_SEQ)} aa)
- modelSeeds: [1] (single seed; AF3 averages 5 diffusion samples per seed)

## What to record per result
For each completed job, download the `.cif` and JSON; from the JSON note:
- `iptm` (interface pTM, the headline number)
- `ptm` (overall TM)
- `chain_pair_iptm[0][1]` (A-B specific iptm)
- `ranking_score` (AF3 composite)

Save consolidated TSV at `results/stage3/af3_web/af3_scores.tsv` with columns:
target_id, iptm, ptm, ab_iptm, ranking_score

## Pass criteria (cross-validation w/ Chai-1)
- AF3 ipTM >= 0.6: confirms Chai-1's call
- AF3 ipTM 0.4-0.6: ambiguous (manual interface inspection)
- AF3 ipTM < 0.4: contradicts Chai-1 (likely false positive)
""")
    print(f"\n[DONE] {len(jobs)} job files in {out_dir}/")
    print(f"  Batch upload: {batch_path}")
    print(f"  Instructions: {instr}")


if __name__ == "__main__":
    main()
