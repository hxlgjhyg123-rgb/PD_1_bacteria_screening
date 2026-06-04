# Stage 3 Cross-Validation Results (2026-05-16)

## Inputs
- Chai-1 batch: 504 candidates (loose pool, single-sequence mode, no MSA)
- Boltz-2 cross-val: top 10 Chai-1 candidates (with `--use_msa_server` ColabFold)
- Taxonomy: UHGG MMseqs2 (relaxed 30%id / 50%cov vs uhgp-90) + UniProt direct (AFDB) + NCBI BLAST nr (top 7, async)
- AF3 web: 25 JSON jobs prepared in `results/stage3/af3_web/_batch.json`, awaiting manual upload

## Headline numbers
| Tool | Threshold | N pass |
|---|---|---|
| Chai-1 ipTM≥0.6 | (single-seq) | 7/504 |
| Chai-1 ipTM≥0.5 | (single-seq) | 21/504 |
| Boltz-2 ipTM≥0.6 | (top 10 Chai) | **10/10** |
| Cross-tool agreement (both ipTM≥0.6) | top 10 | 7/10 |

## Top 10 candidates (cross-tool)
| target_id | Chai-1 ipTM | Boltz-2 ipTM | Boltz pLDDT | Notes |
|---|---|---|---|---|
| MGYP000942814824 | 0.691 | 0.744 | 0.87 | MGnify (no UHGG) |
| MGYP000735692062 | 0.682 | 0.847 | 0.91 | MGnify |
| MGYP000334548624 | 0.674 | 0.783 | 0.92 | **BLAST→Crassostrea (oyster) 58% id 4e-39** — eukaryotic contamination? |
| MGYP000288405346 | 0.672 | 0.825 | 0.87 | MGnify |
| MGYP000654304025 | 0.662 | 0.818 | 0.86 | MGnify |
| MGYP000658859588 | 0.655 | 0.840 | 0.86 | Stage 1 rank #29 (highest priority) |
| MGYP003596135904 | 0.627 | 0.617 | 0.83 | borderline |
| MGYP001583034925 | 0.571 | 0.699 | 0.83 | **UHGG hit→Vibrio parahaemolyticus** 30.8% id (marine, not gut) |
| MGYP000464232814 | 0.554 | 0.840 | 0.92 | Chai miss / Boltz strong → reconsider |
| MGYP002714340710 | 0.547 | 0.862 | 0.89 | Chai miss / Boltz strong |

## Key biological findings
1. **Top candidates are NOT in UHGG** (24/25 fail 30%/50% MMseqs2 vs uhgp-90). These are *non-gut metagenomic* MGnify entries.
2. **EUKARYOTIC CONTAMINATION CONFIRMED (3/7 top MGnify candidates)**:
   - MGYP000334548624 → *Crassostrea virginica* (Eastern oyster), pid 60.8% qcov 94% E=1.4e-40
   - MGYP000654304025 → *Tigriopus californicus* (marine copepod), pid 77.1% qcov 100% E=7e-76
   - MGYP000658859588 → *Desmophyllum pertusum* (cold-water coral), pid 80.2% qcov 94% E=1.2e-56

   All three are marine invertebrates with Ig-fold / B7-family proteins; their high ipTM reflects real (not mimicked) checkpoint-family homologs incorrectly assembled into MGnify metagenomes.
3. **3/7 confirmed bacterial via EBI UniRef90 BLAST**:
   - MGYP000942814824 → *Fluviicoccus sp.* (Pseudomonadota, freshwater), pid 77.2%
   - MGYP000735692062 → *Trebonia kvetii* (Actinomycetota, soil), pid 33.8% (low id = potential novel mimic)
   - MGYP003596135904 → *Verrucomicrobiota bacterium*, pid 46.8% (Akkermansia phylum)
4. **1/7 is a novel sequence with NO UniRef90 hit** (MGYP000288405346, 123 aa). This is the most intriguing candidate — could be a genuinely novel bacterial PD-L1 mimic not represented in any reference DB.
5. **AFDB AF-A0A1H1LXA1** = *Microterricola viridarii* (Actinomycetota, soil/rhizosphere) — a credible bacterial candidate, though Chai-1 ranks it #18 (ipTM=0.51).
6. **MSA effect**: Chai-1 (no MSA, single-seq) ipTM ~0.55-0.69; Boltz-2 (with ColabFold MSA) ipTM ~0.62-0.86 on same candidates. MSA boosts ipTM but ranking stays consistent.

## Top 7 final classification
| target_id | Chai/Boltz ipTM | Origin | Notes |
|---|---|---|---|
| MGYP000942814824 | 0.69 / 0.74 | ✅ Fluviicoccus (Bacteria) | Strongest cross-tool + bacterial |
| MGYP000735692062 | 0.68 / 0.85 | ✅ Trebonia kvetii (Actinomycetota) | Bacterial, low pid → potential novel mimic |
| MGYP000334548624 | 0.67 / 0.78 | ❌ Crassostrea (oyster) | EUK CONTAM — drop |
| MGYP000288405346 | 0.67 / 0.82 | 🔬 No UniRef90 hit | Novel, requires AFDB sequence search |
| MGYP000654304025 | 0.66 / 0.82 | ❌ Tigriopus (copepod) | EUK CONTAM — drop |
| MGYP000658859588 | 0.65 / 0.84 | ❌ Desmophyllum (coral) | EUK CONTAM — drop |
| MGYP003596135904 | 0.63 / 0.62 | ✅ Verrucomicrobiota | Bacterial, Akkermansia phylum |

## Risk assessment (final)
- **43% (3/7) of top MGnify candidates are eukaryotic contamination** — the high-ipTM signal in MGnify hits was substantially polluted by real eukaryotic Ig-fold homologs (oyster, copepod, coral)
- Curated pool: 22/25 of top 25 pass the eukaryote filter; only 4/25 have confirmed bacterial origin (3 MGnify-BLAST + 1 AFDB), 18 remain untested
- AFDB candidates (taxonomically annotated) are safe but cap out at ipTM=0.51
- One MGnify candidate (MGYP000288405346) has no UniRef90 hit — could be novel mimic or truly unique sequence; merits deep follow-up

## AFDB candidates (taxonomy-confirmed, all bacterial)
Top AFDB candidates with verified phyla (parsed from local PDB headers + UniProt taxonomy):

| target_id | Chai ipTM | Organism | Phylum |
|---|---|---|---|
| AF-A0A1H1LXA1 | 0.510 | Microterricola viridarii | Actinomycetota |
| AF-A0A7Y2EGH5 | 0.459 | Flavobacteriaceae bacterium | **Bacteroidota** |
| AF-A0A401FTA4 | 0.454 | Desulfonema ishimotonii | Thermodesulfobacteriota |
| AF-A0A8J7QFN4 | 0.452 | Acanthopleuribacter pedis | Acidobacteriota |
| AF-A0A925GVF4 | 0.452 | Bryobacteraceae bacterium | Acidobacteriota |
| AF-A0A7C3TA17 | 0.394 | Phycisphaerales bacterium | Planctomycetota |
| AF-A0A2V5PM71 | 0.327 | Verrucomicrobiota bacterium | **Verrucomicrobiota** (Akkermansia phylum) |
| AF-A0A1I4ISJ8 | 0.246 | Gracilibacillus orientalis | **Bacillota** |
| AF-A0A2N5M1D5 | 0.230 | Peribacillus deserti | **Bacillota** |
| AF-S7XAS7 | 0.229 | Winogradskyella psychrotolerans | **Bacteroidota** |

13 distinct phyla represented in top 30 AFDB by ipTM, including major gut phyla: **Bacteroidota, Verrucomicrobiota, Bacillota, Pseudomonadota**.

## The strategic dichotomy
- **MGnify path (high ipTM, taxonomy unknown)**: ipTM 0.6-0.7+; at least 1/7 confirmed as eukaryotic contamination (oyster); origin of others to be determined.
- **AFDB path (lower ipTM, taxonomy known)**: ipTM 0.23-0.51; all confirmed bacterial across diverse phyla including gut-relevant ones.

Project ground-truth target is "bacterial PD-L1 mimics" — AFDB candidates align directly with that goal even at lower ipTM. MGnify high-ipTM candidates need a taxonomy gate before being declared bacterial.

## Next steps
1. ⏳ Wait for NCBI BLAST nr top 7 (running, expect ~30 min total). Then BLAST top 8-25 selectively.
2. **Filter rule**: drop any MGnify candidate whose best BLAST hit is to Eukaryota at >50% identity / >80% qcov.
3. After taxonomy gate: final pool = (MGnify-bacterial-confirmed) ∪ (AFDB top by ipTM/diversity)
4. Stage 3 interface analysis (`extract_interface.py`) on the curated final list to confirm PD-1 binding interface (key residues: Y56, E58, R113, M115, A121, D122, Y123, R125 on PD-L1 side).
5. Optional: AF3 web verification on the curated final list (use `_batch.json`).
