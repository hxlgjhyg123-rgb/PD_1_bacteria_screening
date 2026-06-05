# Stage 5: Symmetric PD-1 Mimicry Pipeline — Design Spec

## Why this exists

The original four-stage pipeline searches for bacterial proteins that **mimic PD-L1 to bind PD-1**. This spec adds a mirror pipeline searching for bacterial proteins that **mimic PD-1 to bind PD-L1**. The two pipelines are mechanistically orthogonal and complementary; together they cover both faces of the PD-1/PD-L1 axis.

Found candidates would act as **soluble PD-1 decoys** — they bind host-cell PD-L1 (on tumour cells, antigen-presenting cells, or epithelium) and prevent it from engaging T-cell PD-1. This is the same therapeutic outcome as checkpoint-inhibitor antibodies (anti-PD-L1) but achieved by bacteria.

## Design decisions (locked, mirror Stage 0)

| Decision | Choice | Reason |
|---|---|---|
| Search universe | Full UHGG gut bacteria proteome | Same as Stage 1 |
| Reference structure | PD-1 (Q15116) AFDB AF-Q15116-F1 (residues 34-150) | Project standard PD-1 ECD construct |
| Reference complex | PDB 4ZQK chain B = PD-1 (residues 33-150), interacting with chain A = PD-L1 IgV | Same crystal structure, symmetric use |
| Canonical PD-1 → PD-L1 contact residues (on PD-1 side) | T36, V64, N66, Y68, K78, A132, I134 (subset of 24 PD-1 interface residues) | Mirror of Stage 0 "PD-L1 canonical residues" |
| Multi-strategy intersection | Full PD-1 ECD (residues 34-150) + IgV domain only + interface patch | Same triple-strategy schema |
| Foldseek databases | search.foldseek.com (afdb50 + mgnify_esm30 + pdb100) | Same as Stage 1 |
| Human-homolog hard exclude | E < 1e-10 AND identity > 30% to human PD-1 | Same as Stage 2 |
| Complex predictor | Boltz-2 @ 12 recycles + AF3 web at top-30 | Same as Stage 3-4 |

## Sequence references

**PD-1 ECD (chain B in 4ZQK; query for this pipeline)**:
```
PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC
RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE
```
(residues 34-150 of UniProt Q15116; 117 aa)

**PD-L1 ECD (chain A in 4ZQK; target for complex prediction)**:
- Full ECD: UniProt Q9NZQ7 residues 19-238 (220 aa)
- IgV only (used in 4ZQK): residues 19-134 (116 aa)

## Stage 1' — online Foldseek (PD-1 as query)

### Input
- `AF-Q15116-F1.pdb` (PD-1 ECD) — full
- `Q15116_IgV.pdb` (residues 34-127) — IgV domain only
- `Q15116_interface.pdb` (24 PD-1 interface residues from 4ZQK, 5Å heavy-atom contact) — interface patch

### Method
1. Upload each PDB to search.foldseek.com, query all 3 databases (afdb50, mgnify_esm30, pdb100).
2. taxfilter=Bacteria (NCBI taxid 2) — exclude vertebrate PD-1 paralogs.
3. Capture top 1000 per query per database.
4. Use Foldseek `prob` field as similarity (same as Stage 1).
5. Merge into `stage1_pd1_pool.tsv`.

### Expected scale
- Same order as Stage 1 (~2000-4000 candidates after dedup).
- Different shape: PD-1's IgV is shorter/structurally simpler than PD-L1's tandem IgV+IgC, so might be slightly fewer hits.

### Outputs
- `results/phase5/tracks_D_pd1_symmetric/stage1_online/candidate_pool.tsv`
- ~150 MB scratch FASTAs

### Done criteria
≥1000 unique candidates after dedup; phylum diversity ≥10.

## Stage 2' — structural intersection + filtering

### Mirror Stage 2 with PD-1 references

| Strategy | Reference structure | TM-score threshold |
|---|---|---|
| Full PD-1 ECD | AF-Q15116-F1 residues 34-150 | TM-score ≥ 0.5 |
| IgV-only | AF-Q15116-F1 residues 34-127 | TM-score ≥ 0.5 |
| Interface patch | 24-residue 4ZQK PD-1 interface | Foldseek prob ≥ 0.3 |

Final pool = **2-of-3 intersection** (same as Stage 2, since interface-patch strategy is unreliable for non-contiguous patches).

### Human-homolog filter
- Hard exclude: BLAST query vs UniProt Q15116 — E < 1e-10 AND identity > 30 %
- Soft HGT flag: retain but tag if HGT-suspicious

### UHGG gut filter
Same MMseqs2 vs uhgp-90 (or uhgp-50 if disk-constrained); narrow to gut-confirmed proteins.

### Outputs
- `results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pool.tsv`
- Expected: ~100-300 strict gut candidates.

## Stage 3' — Boltz cross-validation

### Mirror Stage 4 rescreen architecture

For each Stage 2' candidate:
1. Predict complex: PD-L1 ECD (residues 19-238) + candidate.
2. Use Boltz-2 @ 12 recycles + ColabFold MSA on Modal A10G.
3. Score: ipTM ≥ 0.6 → Tier 2 pass.
4. Compute canonical PD-L1 interface residues hit (from 4ZQK chain A) — same 8 canonical PD-L1 residues used in PD-L1-mimic pipeline, but now as the *target* contact set.

### Outputs
- `results/phase5/tracks_D_pd1_symmetric/stage3/rescreen_pd1.tsv`
- Expected: ~50-100 Tier 2 passes (if base rate similar to Stage 4).

## Stage 4' — AF3 web verification

- Top 30 by canonical PD-L1 residues + spatial overlap + Boltz ipTM.
- AF3 web batch JSON (10/day quota over ~3 weeks).
- ipTM ≥ 0.6 = AF3-confirmed.
- Expected: 3-5 AF3-confirmed candidates (~10 % pass rate from Stage 4 empirical).

## Stage 5' — final candidate report

- Same handoff structure as `results/stage4/final_2_deep_dive.md`.
- Likely deliverable: 2-5 PD-1-mimic candidates joining the 2 PD-L1-mimic candidates → 4-7 final wet-lab list.

## Compute + wall-time budget

| Stage | Cost | Wall time |
|---|---|---|
| 1' Foldseek online | $0 | 1-3 hours (sequential due to web API) |
| 2' filtering | $0 (local) | 1 day (UHGG download + MMseqs runs) |
| 3' Boltz rescreen | ~$300-500 Modal | 1-2 weeks (parallel batches) |
| 4' AF3 web | $0 (AF3 free) | 3-4 weeks (10/day uploads) |
| 5' synthesis | $0 | 1 day |
| **Total** | **~$300-500** | **~1.5-2 months** |

## Risk

- **PD-1 IgV-only is structurally simpler than PD-L1 IgV+IgC**; expect fewer high-quality structural hits. May need to relax Foldseek prob threshold.
- **Bacterial PD-1 mimicry has even weaker prior than PD-L1 mimicry**; could come up empty. Use same "2 final candidates is honest delivery" mindset.
- **Boltz over-confidence bias** (documented in Stage 4): the same 90% AF3 false-positive rate may apply. Plan around it from the start with cap on top-N at 30 → AF3 sweep.

## Dependencies on Phase 5 tracks A/B/C

None — this pipeline is fully self-contained. Can run in parallel with the other tracks.

## Open questions to resolve before launch

1. **Construct length**: AF3 web has soft limits on total sequence length (~3000 aa total). PD-L1 (220 aa) + candidate (avg 150-200 aa) = ~400 aa total; no problem.
2. **Reference PD-L1 conformation**: 4ZQK chain A is IgV only (residues 19-134). Use it directly OR use AFDB AF-Q9NZQ7-F1 (full ECD)? Recommendation: use IgV-only for Stage 3' Boltz (matches Stage 4 PD-1 ECD-only approach). Full ECD optional for AF3 verification.
3. **Should we also do "PD-1 + PD-L2" symmetric search?** PD-1 has TWO ligands (PD-L1 and PD-L2). Bacterial mimic of PD-L2 → also blocks PD-1. Future Stage 6'. Not part of this spec.

## Decision

Spec locked. Implementation deferred to its own multi-month project. Use this spec as the implementation contract when starting Stage 1'.

## Next concrete action when implementation starts

1. Fetch AF-Q15116-F1.pdb from AFDB; verify residues 34-150.
2. Extract 24 PD-1 interface residues from 4ZQK chain B using 5Å heavy-atom contact to chain A.
3. Build the 3 query PDBs.
4. Submit to search.foldseek.com (use `scripts/stage1/foldseek_online.py` adapted for PD-1).
5. Track in `docs/superpowers/plans/2026-XX-XX-stage5-pd1-symmetric-execution.md`.
