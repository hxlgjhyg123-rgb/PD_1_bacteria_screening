# AF3 Web Upload — Top 25 Candidates

## Quick path (batch upload, recommended)
1. Open https://alphafoldserver.com
2. Click **New job** -> **Continue from JSON**
3. Drag-drop `_batch.json` (contains all 25 jobs as an array)
4. AF3 enqueues all jobs in parallel; ~10-30 min each, queue may take hours
5. Daily quota: 30 jobs/day for free tier; if exhausted, batch_split.sh below

## Single-job path (manual)
For each `<MGYP>.json` file in this dir:
1. AF3 -> New job -> Continue from JSON -> drop file
2. Submit

## Inputs
- Chain A: candidate sequence (extracted from data/structures/{afdb,mgnify}/<id>.pdb chain A)
- Chain B: PD-1 ECD (Q15116 residues 34-150, 117 aa)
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
