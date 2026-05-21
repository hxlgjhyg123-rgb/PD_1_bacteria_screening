# AF3 Curated Priority List

Filter: `curated_keep=True` (eukaryote-contamination removed).

PD-1 chain B = UniProt Q15116 residues 34-150, 117 aa (same as Chai-1 / Boltz-2).

## Priority order

| # | target_id | Chai ipTM | Boltz ipTM | Origin | Organism | Phylum |
|---|---|---|---|---|---|---|
| 1 | AF-A0A1H1LXA1-F1-model_v6 | 0.510 | — | afdb_bacterial | nan | Actinomycetota |
| 2 | MGYP000942814824 | 0.691 | 0.744 | mgnify_blast_bacterial | Fluviicoccus sp. | nan |
| 3 | MGYP000735692062 | 0.682 | 0.847 | mgnify_blast_bacterial | Trebonia kvetii | nan |
| 4 | MGYP003596135904 | 0.627 | 0.617 | mgnify_blast_bacterial | Verrucomicrobiota bacterium | nan |
| 5 | MGYP000288405346 | 0.672 | 0.825 | mgnify_unknown | nan | nan |
| 6 | MGYP001583034925 | 0.571 | 0.699 | mgnify_unknown | nan | nan |
| 7 | MGYP000464232814 | 0.554 | 0.840 | mgnify_unknown | nan | nan |
| 8 | MGYP002714340710 | 0.547 | 0.862 | mgnify_unknown | nan | nan |
| 9 | MGYP000261976167 | 0.541 | — | mgnify_unknown | nan | nan |
| 10 | MGYP000535429661 | 0.541 | — | mgnify_unknown | nan | nan |

## Upload steps
1. Open https://alphafoldserver.com (Google account required)
2. Click **New job** → **Continue from JSON**
3. Upload `_batch_curated.json` from this dir (one click submits all 10 jobs)
4. AF3 enqueues jobs in parallel; ~10-30 min each on free tier
5. Daily quota: 30 jobs/day free; this batch uses 10/30 → safe

## When done
Download each job's ZIP (button per result). Place ZIPs in `results/stage3/af3_web/downloads/` then run:
```bash
python scripts/stage3/parse_af3_results.py
```
Will produce `results/stage3/af3_web/af3_scores.tsv` ready to merge into `cross_validation.tsv`.