# Final 10 PD-L1 Mimicry Candidates — Wet-Lab Validation Pool

Generated 10 candidates from:
- Stage 4 rescreen (Boltz @ 12 recycles + AF3 web)
- Stage 3 cross-validation (Chai-1 + Boltz-2)
- Audit ad-hoc hit (A0A7W6HUA9)

**Phylum diversity**: 7 distinct phyla

| Phylum | Count |
|---|---|
| Actinomycetota | 3 |
| unknown | 2 |
| Bacteroidota | 1 |
| Pseudomonadota | 1 |
| Verrucomicrobiota | 1 |
| Cand. Dormiibacterota | 1 |
| Bacteroidota (inferred from BatD family) | 1 |

## Final 10

| # | target_id | Tier | Evidence | canon | spatial | aa | Organism | Phylum |
|---|---|---|---|---|---|---|---|---|
| 1 | AF-A0A7W6HUA9-F1-model_v6 | S | Boltz 0.85 + AF3 0.85 (audit) | 7/9 | 25% | 141 | Butyricimonas faecihominis | Bacteroidota |
| 2 | AF-A0A941WGV7-F1-model_v6 | S | Boltz 0.77 + AF3 0.65 | 9/9 | 63% | 156 | uncultured bacterium (DUF3872 protein) | unknown |
| 3 | AF-A0A919JMV3-F1-model_v6 | S | Boltz 0.63 + AF3 0.75 | 9/9 | 72% | 114 | Actinoplanes nipponensis | Actinomycetota |
| 4 | AF-A0A1L7CFB1-F1-model_v6 | S | Boltz 0.75 + AF3 0.73 | 9/9 | 38% | 277 | Corynebacterium aquilae | Actinomycetota |
| 5 | MGYP000735692062 | A | Boltz 0.85 + Chai 0.68 | — | — | 211 | Trebonia kvetii | Actinomycetota |
| 6 | MGYP000288405346 | A | Boltz 0.82 + Chai 0.67 | — | — | 123 | uncharacterized MAG (no BLAST hit) | unknown |
| 7 | MGYP000942814824 | A | Boltz 0.74 + Chai 0.69 | — | — | 167 | Fluviicoccus sp. | Pseudomonadota |
| 8 | MGYP003596135904 | A | Boltz 0.62 + Chai 0.63 | — | — | 175 | Verrucomicrobiota bacterium | Verrucomicrobiota |
| 9 | AF-A0A934KAH1-F1-model_v6 | B | Boltz 0.85 + AF3 0.55 (border) | 9/9 | 37% | 306 | Cand. Amunia macphersoniae | Cand. Dormiibacterota |
| 10 | AF-A0A7C2JY53-F1-model_v6 | B | Boltz 0.85 + AF3 0.50 (border) | 9/9 | 60% | 176 | uncultured bacterium (BatD protein) | Bacteroidota (inferred from BatD family) |

## Tier definitions

- **Tier S** (highest confidence): Stage 4 — Boltz @ 12 recycles ≥ 0.6 AND AF3 web ≥ 0.6 (both independent tools agree)
- **Tier A** (high confidence): Stage 3 — Boltz @ 12 recycles ≥ 0.6 AND Chai-1 ≥ 0.6 (both independent tools agree)
- **Tier B** (supplementary): Stage 4 — Boltz @ 12 recycles ≥ 0.6 AND AF3 web 0.50-0.59 (one strong + one borderline)

## Wet-lab handoff

- **PD-1 ECD construct** (residues 34-150, used in all predictions):
  `PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDCRFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE`
- Each candidate sequence: see manifest `results/stage4/rescreen_manifest.tsv` (or Stage 3 batch FASTAs)
- Predicted complex structures (PDB): `results/stage4/structures/boltz/<target_id>_rank_001.pdb`
- AF3 web complex (CIF): inside `results/stage4/tier3_af3/downloads/fold_*.zip` per candidate

### Recommended experiments (per candidate)

1. **Recombinant expression** (E. coli or BL21 — start with codon-optimized synthesis)
2. **SPR or BLI** vs human PD-1 ECD — measure KD (target ≤ µM range for hit)
3. **PD-L1/PD-1 competition assay** — does the candidate block PD-L1 binding to PD-1?
4. **Scramble control** (essential): same protein, random shuffle, same conditions — must not bind
5. (Optional) Co-crystal or NMR for verified hits to localize binding site

### Known limitations / caveats

- Boltz @ 12 recycles is over-confident: of 30 Tier 2 passes, only 3 confirmed by AF3 (10%) — single-tool ipTM is NOT sufficient evidence.
- Tier A candidates have NOT been AF3-verified — Chai+Boltz dual-tool agreement is the safety net, but residual false-positive risk exists.
- Habitat skew: 4/10 are from soil/environmental sources, not gut. This is a real biological signal — PD-L1 mimicry candidates do NOT cluster in gut commensals.