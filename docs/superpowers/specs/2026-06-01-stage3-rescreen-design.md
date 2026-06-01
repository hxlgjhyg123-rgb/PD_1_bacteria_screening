# Stage 3 Rescreen — Design Spec

**Date**: 2026-06-01
**Trigger**: Audit of A0A7W6HUA9 revealed Chai-1 with no-MSA + 3 recycles systematically under-predicts real binders. The pipeline found A0A7W6HUA9 (Stage 1 IgV rank #4, Foldseek prob 1.0) and routed it correctly through Stage 2 (strict gut-confirmed pool), but Chai-1 in Stage 3 assigned it ipTM 0.156 (rank 414/464), burying it. Re-running with AF2-Multimer + MSA + 12 recycles gave ipTM 0.85 with 7/9 canonical PD-1 footprint residues hit and 89% spatial overlap with PD-L1. The same gap likely buried other real candidates.

## 1. Background

**Methodology gap**: Chai-1 and Boltz-2 with their default 3-recycle settings (and Chai-1 with no MSA) do not give AF2-family models enough iterations to "snap" into the docked state for many real binders. Empirically, AF2-Multimer logs show ipTM jumps from ~0.1 to ~0.9 between recycles 7-10. Three recycles is below this threshold, producing systematic false negatives.

**Impact on project**: Stage 3 cross_validation.tsv (25 candidates) is methodologically incomplete. All 7 strong binders are MGnify metagenomic entries; zero AFDB bacterial-confirmed candidates passed Chai-1's 0.6 threshold, with max Chai-1 ipTM ~0.42 among 123 AFDB candidates. This is biologically implausible — we expect real bacterial Ig-fold proteins to engage PD-1 in some cases — and the A0A7W6HUA9 finding confirms it is methodological, not biological.

## 2. Scope

**Candidates to rescreen** (2013 total):
- **123 AFDB candidates** that passed Stage 2 strict (already in Chai-1 batch but suppressed by methodology)
- **18 MGnify_unknown candidates** in current cross_validation.tsv that lack BLAST verification (fix two problems at once: rescreen AND classify)
- **1872 AFDB candidates** that appeared in Stage 1 but were filtered out by Stage 2's 2-of-3 Foldseek intersection or human-paralog hard-exclude — those filters use weaker signals than AF2 complex prediction can provide

**Out of scope**:
- 1564 MGnify candidates lost in Stage 2 (high contamination risk; if Tier 1+2 yields insufficient candidates, can revisit)
- Stage 1 hits below the rank-cutoff used in `candidate_pool.tsv` (we trust Stage 1's Foldseek-based pre-filter)

## 3. Architecture (3-tier funnel)

```
2013 candidates
    │
    ├──► AF2-Multimer + MSA + 12 recycles ──┐
    │    (Modal A10G, 5 models × 1 seed)    │
    │                                       │
    ├──► Boltz-2 + MSA + 12 recycles ───────┤  Tier 1: parallel double-tool
    │    (Modal A10G, 1 sample/diff)        │
    │                                       ▼
    │              Combined scores per candidate
    │
    ▼
Tier 2: AND-filter (both ipTM ≥ 0.6) AND (interface OR spatial overlap)
    │
    ▼
~10-30 candidates  ──► User manual upload to AF3 web (alphafoldserver.com)
                       Tier 3: gold-standard third-tool verification
    │
    ▼
AF3-confirmed pool
    │
    ▼
Stage 4 final 10 selection (existing CLAUDE.md diversity criteria)
```

## 4. Components

### 4.1 Tier 1: Bulk parallel screen

Two independent screening runs over the same 2013-candidate set:

**Tool A: AF2-Multimer via ColabFold (localcolabfold on Modal)**
- GPU: **A10G** (Ampere — Ada/L40S has known PTX-fallback issue with localcolabfold's jaxlib)
- Model: `alphafold2_multimer_v3`
- MSA: `--msa-mode mmseqs2_uniref_env` (ColabFold MSA server)
- Recycles: `--num-recycle 12`
- Models: `--num-models 5`
- Seeds: 1 (default — single seed × 5 models = 5 predictions per candidate)
- Concurrency: Modal `predict_complex.map()` with 16-way parallelism

**Tool B: Boltz-2 (existing Modal infrastructure)**
- GPU: **A10G** (Boltz/PyTorch supports L40S fine too, but standardize on A10G for fleet consistency and shared image base with Tool A)
- MSA: `--use_msa_server` (ColabFold MSA server, same as A)
- Recycles: `--recycling_steps 12` (vs current default 3)
- Diffusion samples: `--diffusion_samples 1` (cost-vs-noise tradeoff; 1 is enough at high recycle count)
- Concurrency: Modal `predict_boltz.map()` with 16-way parallelism

Both pull candidate sequences from existing `data/structures/{afdb,mgnify}/<id>.pdb`. The 1872 Stage-1-lost AFDB candidates do not yet have local PDBs — need to fetch via the existing `scripts/stage2/download_structures.py` patterns.

**Internal positive controls**: include the current 7 strong binders + A0A7W6HUA9 in the run so we can verify the new pipeline reproduces their high ipTM. Cost ~$2, negligible.

### 4.2 Tier 2: Combined filter

Pass criteria — must satisfy BOTH:

1. **Score gate**: `af2_iptm ≥ 0.6 AND boltz_iptm ≥ 0.6`

2. **Site gate** (either subcriterion):
   - **Canonical interface**: rank_001 PDB shows ≥3 of the canonical PD-1 → PD-L1-binding residues {N66, Y68, K78, D85, A86, K131, A132, I134, E136} (UniProt Q15116 numbering, mapped from PDB resseq accounting for construct offset)
   - **Spatial mimicry**: after superposing predicted PD-1 onto 4ZQK PD-1, ≥50% of candidate Cα atoms are within 5 Å of the nearest PD-L1 Cα atom (geometric occupation of PD-L1's footprint)

Rationale for two-criterion combined gate: A0A316RCM8 had ipTM 0.92 but 0/17 canonical site hits — a pure-ipTM filter would have falsely promoted it. The site/spatial criterion catches off-target docks. Either subcriterion suffices since some real candidates may use a different residue set but occupy the right space, and vice versa.

### 4.3 Tier 3: AF3 web gold standard

User manually uploads Tier 2-passing candidates (estimated 10-30) to alphafoldserver.com. Each `chainA:chainB` pair becomes one job. 30 jobs/day quota suffices. AF3 ipTM threshold: same ≥0.6.

User downloads result ZIPs to Downloads folder; the existing parser (`scripts/stage3/parse_af3_results.py` from prior plan + manual extraction we've done) reads them.

## 5. Output schema

**Primary output**: `results/stage4/rescreen_v2.tsv`

| Column | Type | Description |
|---|---|---|
| target_id | str | UniProt AC or MGYP ID |
| source | enum | `afdb_stage2_strict` / `mgnify_unknown_revalidate` / `afdb_stage1_lost` / `control_existing` |
| af2_iptm | float | AF2-Multimer rank_001 ipTM (Tier 1A) |
| af2_iptm_mean | float | Mean ipTM across 5 AF2 models |
| boltz_iptm | float | Boltz-2 rank_001 ipTM (Tier 1B) |
| canonical_hits | int | Count of {N66,Y68,K78,D85,A86,K131,A132,I134,E136} hit |
| canonical_residues | str | Comma-list of hit residues |
| pdl1_spatial_overlap_pct | float | % of candidate Cα <5 Å from PD-L1 Cα in 4ZQK frame |
| tier2_pass | bool | Combined gate result |
| af3_iptm | float | AF3 web rank_001 ipTM (Tier 3, populated after manual run) |
| tier3_pass | bool | AF3 ≥0.6 |
| blast_organism | str | EBI BLAST top hit organism (Modal-forwarded BLAST) |
| blast_domain | str | Bacteria / Eukaryota / Archaea |
| blast_pident | float | Top hit identity |
| curated_keep | bool | Final inclusion in Stage 4 candidate pool |

**Auxiliary outputs**:
- `results/stage4/rescreen_v2_all_predictions.tsv` — every Tier 1 prediction's ipTM/pTM (40-ish per candidate × 2013 = ~80k rows) for distribution analysis
- `results/stage4/rescreen_v2_interface.tsv` — full per-candidate Tier 2 interface analysis
- `results/stage4/structures/{af2,boltz}/rank_001/<id>.pdb` — rank_001 structures only (gitignore rest)

## 6. Infrastructure & cost

| Item | Estimate |
|---|---|
| AF2 GPU-hours (2013 × 7 min / 60) | 235 GPU-hr |
| Boltz GPU-hours (2013 × 3 min / 60) | 100 GPU-hr |
| Total Modal A10G @ $1.10/hr | **~$370** |
| BLAST for new Tier 2 hits (~30 × $0.01 via Modal forward) | ~$0.50 |
| AF3 web (user-side) | Free |
| Tier 2 analysis (local CPU) | Free |
| **Total grand** | **~$370** |

**Wall clock**: With 16-way Modal concurrency, ~1 day for Tier 1. Tier 2 analysis local (minutes). Tier 3 AF3 web ~1-2 days user-side. End-to-end: 2-4 days.

**Spending guardrail**: User sets Modal spending cap at **$500** (20% buffer) before dispatch. Modal pauses on cap.

## 7. Validation & Risks

### 7.1 Internal positive controls
Existing 7 strong binders + A0A7W6HUA9 = 8 positive controls included in Tier 1. **Success criterion**: ≥7/8 reproduce ipTM ≥0.6 in both AF2 and Boltz. If <7/8, the pipeline has an issue and we don't trust Tier 1 output.

### 7.2 Negative control (optional, cheap)
Include A0A316RCM8 (89 aa, scramble-validated as nonspecific). **Success criterion**: should fail Tier 2 (either ipTM <0.6 in both tools, or fails site gate).

### 7.3 Risks

| Risk | Mitigation |
|---|---|
| AF2 still slow on A10G (>10 min/candidate) | Empirical estimate; if true, fall back to fewer models (3 instead of 5) or accept longer wall-clock |
| Modal billing exceeds estimate | Hard cap set in account |
| Many candidates lack AFDB structures (1872 lost ones) | Fetch on-demand via existing `download_structures.py`; some may not exist, skip those (expected ~5-10% miss rate) |
| Too many candidates pass Tier 2 (>30, exceeds AF3 day-quota) | Rank by `af2_iptm * boltz_iptm * canonical_hits_normalized` and take top 30 |
| Tier 2 gate too strict, only 0-3 candidates pass | Relax to single-tool ≥0.6 + site gate, document the relaxation in decision log |
| Boltz behaves anomalously (we have less prior on Boltz + 12 recycles) | Internal controls catch this; if 8/8 positives fail Boltz, investigate Boltz settings before continuing |

## 8. Success criteria

The rescreen succeeds if:
1. Pipeline reproduces existing 7+1 positive controls (≥7/8 pass Tier 2)
2. Yields **at least 5 new candidates** beyond the existing 25 cross_val pool (validates that the audit hypothesis is correct)
3. New candidates have proper bacterial source verification (BLAST domain=Bacteria)
4. Final pool (existing + new) has enough diversity to satisfy CLAUDE.md's Stage 4 constraints (≥5 phyla, ≥3 subcellular localizations, ≥3 source-type representation)

If fewer than 5 new candidates emerge, the audit hypothesis is partially refuted — Chai-1's gap was real for A0A7W6HUA9 specifically but not systemic. Even in this case, the rescreen has value because the 7+1 controls and A0A316RCM8 negative control validate the methodology going forward.

## 9. Out-of-scope follow-ups

- Re-screening Stage 1 MGnify candidates lost in Stage 2 (1564 entries): postponed unless Tier 2 yield is insufficient
- Adding a third tool (e.g., physics-based ZDOCK) for triple-tool consensus: not needed for current decision; can revisit at Stage 4
- Allosteric / non-canonical PD-1 binder retention (the design log entry for A0A316RCM8 proposed a 2D classification — preserved here via the site-gate's OR logic which allows spatial-overlap-only candidates)

## 10. Implementation notes for the plan

The implementation plan (next step via writing-plans skill) should cover:
1. Pre-flight: download missing AFDB structures for the 1872 Stage 1-lost candidates
2. Tier 1A: ColabFold runner script — adapt existing `scripts/stage3/run_colabfold_adhoc.py` to batch mode with map()
3. Tier 1B: Boltz-2 runner — modify `scripts/stage3/run_boltz2_batch.py` to use 12 recycles instead of 3
4. Tier 2: combined parser + interface analyzer (reuse pieces from adhoc analysis)
5. Output integration: build `rescreen_v2.tsv` schema
6. Internal controls: positive (existing 7 + A0A7W6HUA9) + negative (A0A316RCM8) embedded in the batch
7. Cost monitoring during run
8. After Tier 2: prepare AF3 web batch JSON for user
9. After Tier 3: merge AF3 results, generate Stage 4 candidate slate
