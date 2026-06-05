# Track B — AF3 sweep of remaining 328 Tier 2 candidates

**328 candidates** queued in **33 batches of 10**.
Estimated wall time at AF3 free-tier daily limit: ~17-33 weeks.

## Upload schedule (suggested)

Upload one `_batch_sweep_partNNN.json` per day to
https://alphafoldserver.com → New job → Continue from JSON.

Download result ZIPs to `C:\Users\30766\Downloads\` (script auto-scans for
`fold_sweep_*.zip`).

## Integration

Once a batch of ZIPs is downloaded, run:
```
python scripts/phase5/integrate_b_af3_sweep.py
```
This updates `results/stage4/rescreen_v2.tsv` (af3_iptm, tier3_pass columns)
incrementally, so the master Tier S table grows over time.

## Priority

See `PRIORITY.tsv` for the global rank of each job. Higher rank = stronger
Tier 2 signal (canonical_hits → spatial_overlap → boltz_iptm).
