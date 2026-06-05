# Phase 5: Candidate Pool Expansion — Master Spec

## Why

Stage 4 delivered **2 Tier-S triple-tool-confirmed candidates** (A0A941WGV7 + A0A7W6HUA9). The PI requested expansion across 5 orthogonal tracks to widen the pool before the final wet-lab submission. Each track is independent and can be advanced in parallel.

## Track summary

| Track | Goal | Compute cost | User effort | Wall time (realistic) |
|---|---|---|---|---|
| **A** | OMV proteomics cross-reference | $0 | low (verify hits) | 1-3 days |
| **B** | AF3 sweep remaining 328 Tier 2 candidates | $0 (AF3 free) | high (~5/day upload) | ~10 weeks |
| **C** | HHpred profile search (distant homologs) | $0 (local + download) | low (review hits) | 1-2 weeks |
| **D** | PD-1 symmetric mimicry pipeline | ~$300-700 Modal | medium (mirror Stage 1-4) | 2-3 months |
| **E** | All Ig repeats from Citrobacter big adhesin → AF3 | $0 (~30-100 jobs queued) | medium (AF3 uploads) | 1-3 weeks |

**Target output of Phase 5**: expand from 2 → 6-15 Tier-S candidates with documented mechanism diversity (lipoprotein + secreted + OMV + multi-domain repeat carrier + symmetric PD-1 mimic).

---

## Track A — OMV Proteomics Validation

### Goal

For each Tier-S candidate (current 2 + future), check published OMV proteomes of the parent genus to verify the protein is actually packaged/released. Published OMV detection = experimental evidence of host-accessibility, dwarfs any computational topology prediction.

### Method

1. Search PubMed for OMV proteomics of:
   - *Parabacteroides distasonis* (Mager 2020 *Science*; Choi 2020; Yang 2024)
   - *Bacteroides fragilis* OMV proteome (Veith 2017; Park 2021)
   - *Butyricimonas* spp. — likely sparse, may need to fall back on relatives
   - Generic Bacteroidetes OMV catalogs (Elhenawy 2014, Veith 2017)
2. Download supplementary tables (typically Excel or PDF).
3. Build flat UniProt ID list per study.
4. Cross-reference with our candidates (A0A941WGV7, A0A7W6HUA9 + Stage 4 Tier 2 pool, Stage 3 cross_val).
5. Tag each hit with which OMV study found it.

### Outputs

- `results/phase5/tracks_A_omv/omv_proteomes.tsv` — flat protein-id × study matrix
- `results/phase5/tracks_A_omv/candidates_with_omv_evidence.tsv` — our hits with OMV experimental status
- `results/phase5/tracks_A_omv/REPORT.md`

### Done criteria

≥3 published OMV datasets cross-referenced; final 2 candidates annotated with "found in OMV / not found / not tested in this study".

---

## Track B — AF3 Sweep of Remaining 328 Tier 2 Candidates

### Goal

Of Stage 4's 358 Tier 2 passes, only top 30 went through AF3 (3 confirmed). Sweep the remaining 328 to capture more confirmed candidates. Empirical pass rate from top 30 = 10%; predict ~30 more AF3-confirmed candidates.

### Method

1. Filter `rescreen_v2.tsv` for `tier2_pass == True` AND not already AF3-tested → 328 candidates.
2. Sort by `canonical_hits desc, spatial_overlap_pct desc, boltz_iptm desc` (same priority as Track 3).
3. Split into 33 batches of ~10 candidates each (matches AF3 daily quota).
4. Generate `_batch_phase5_partNN.json` files for user to upload one per day.
5. Add `integrate_phase5_af3.py` to parse incoming ZIPs and update `rescreen_v2.tsv`.

### Outputs

- `results/phase5/tracks_B_af3_sweep/batches/_batch_phase5_partNN.json` × 33
- `results/phase5/tracks_B_af3_sweep/PRIORITY.md` — full 328-row priority table
- `results/phase5/tracks_B_af3_sweep/REPORT.md` (rolling, updated as ZIPs arrive)

### Done criteria

All 33 batches generated and queued; ≥10 batches successfully integrated; Tier S candidate count grows incrementally.

---

## Track C — HHpred Profile Search

### Goal

Find distant homologs (15-30% identity) of Tier-S candidates in UniRef30 / UHGG that pairwise BLAST and mmseqs missed. HMM-vs-HMM has ~100× the sensitivity of pairwise sequence comparison. Expected payoff: 10-50 distant homologs per Tier-S, of which 1-3 might be wet-lab-relevant.

### Method

1. Install `hhsuite` via conda.
2. Build HMM profiles from the 4 Tier-S candidates (A0A941WGV7, A0A7W6HUA9, A0A919JMV3, A0A1L7CFB1) using `hhblits` against UniRef30.
3. Search profiles against UHGG-90 + UniRef30 with `hhsearch`.
4. Filter hits at HHpred probability ≥ 80%.
5. Hits with ≥80% probability are queued for AF3 Tier-3 validation (feeds into Track B pipeline).

### Outputs

- `results/phase5/tracks_C_hhpred/profiles/<accession>.a3m` — built HMM profiles
- `results/phase5/tracks_C_hhpred/hits/<accession>_hhr.txt` — top 100 hits per profile
- `results/phase5/tracks_C_hhpred/REPORT.md`

### Done criteria

UniRef30 downloaded (~50 GB) or accessible via online HHpred server; 4 profiles built; ≥20 distant homologs identified; integrated into Track B AF3 queue.

---

## Track D — PD-1 Symmetric Mimicry Pipeline

### Goal

Mirror Stage 1-4 but searching for bacterial proteins that **mimic PD-1 to bind PD-L1** (instead of mimicking PD-L1 to bind PD-1). This is a fundamentally complementary mechanism — if found, two pillars of "bacterial PD-1/PD-L1 axis disruption" instead of one. Major value for publication framing.

### Method (mirrors Stage 1-4 but with PD-1 reference)

1. **Stage 1' (online Foldseek)**: query search.foldseek.com with PD-1 ECD (UniProt Q15116 residues 34-150, AFDB AF-Q15116-F1).
2. **Stage 2' (filtering)**: same architecture, but reference is PD-1, target binder is PD-L1.
3. **Stage 3' (Boltz/Chai)**: predict bacterial-candidate ↔ PD-L1 complexes.
4. **Stage 4' (AF3 validation)**: AF3 web on top candidates.

### Reference data

- PD-1 ECD: UniProt Q15116, residues 34-150
- PD-L1 ECD: UniProt Q9NZQ7, residues 19-238 (project standard)
- Canonical PD-1→PD-L1 contact residues on PD-1 (from 4ZQK): T36, V64, N66, Y68, K78, A132, I134
- Reference complex: PDB 4ZQK chain B (PD-1) bound to chain A (PD-L1)

### Outputs

- `results/phase5/tracks_D_pd1_symmetric/stage1_online/candidate_pool.tsv`
- ... (full Stage 1'-4' mirror)
- `docs/superpowers/specs/2026-06-XX-stage5-pd1-symmetric-design.md` (separate detailed spec, to be written)

### Done criteria

Phase 5 spec only writes the design + Stage 1' execution plan; actual Stage 1'-4' execution is its own multi-month effort tracked separately.

---

## Track E — Citrobacter Big-Adhesin Ig-Repeat Full Scan

### Goal

A0A919JMV3 has 5 weak gut UHGG homologs, the top being MGYG000001705_01184 (3729 aa) in *Citrobacter portucalensis*. Our one-shot extraction (residues 1126-1248) failed AF3 (0.14). But this giant adhesin likely contains ~20-30 Ig repeats; one of OTHER repeats might be a true PD-1 binder while the one we picked is the wrong domain.

### Method

1. Parse MGYG000001705_01184 sequence (and the 4 other UHGG big-adhesin hits) for Ig-fold repeats via HMMER + Pfam Big/I-set/V-set models.
2. Extract each ~100-aa Ig domain with ±10 aa flanks.
3. Generate AF3 batch JSON: PD-1 ECD + each Ig domain.
4. Submit to AF3 (~30-50 jobs total across 5 big proteins).
5. Any Ig domain that passes AF3 ≥ 0.6 = new candidate (with potential gut-bacterial provenance).

### Outputs

- `results/phase5/tracks_E_ig_repeats/big_adhesin_domains.tsv` — domain boundaries per protein
- `results/phase5/tracks_E_ig_repeats/extracted_domains.fasta`
- `results/phase5/tracks_E_ig_repeats/_batch_ig_repeats_partNN.json`
- `results/phase5/tracks_E_ig_repeats/REPORT.md`

### Done criteria

≥30 Ig domains extracted from 5 big adhesins; AF3 batches generated and queued.

---

## Execution order (this session)

| Order | Track | Reason |
|---|---|---|
| 1 | **Spec** (this doc) | Master plan |
| 2 | **E** | Most concrete, all data local, immediate AF3 batches |
| 3 | **B** | Trivial to generate batches; queue user uploads |
| 4 | **A** | Literature search via Agent — long-running but no compute |
| 5 | **C** | Try `conda install hhsuite`; UniRef30 download deferred |
| 6 | **D** | Spec only; full execution is its own project |

## Risk + dependencies

- Track B AF3 sweep will dilute attention if pass rate stays ~10%. Suggest the wet lab proceeds with current 2 candidates in parallel; Phase 5 results either add candidates OR confirm 2 was the right scope.
- Track A depends on literature accessibility (CN→PubMed sometimes flaky); fall back on Google Scholar caches or direct journal supplementary downloads.
- Track C needs UniRef30 (~50 GB) — may exceed local disk; fall back on online HHpred server (slower per-query but no local data).
- Track D is a 2-3 month project; this spec just locks the design.
