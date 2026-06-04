# UHGG Gut-Bacterial Homolog Search — Tier S Candidates #1 & #2

**Search**: `mmseqs2 easy-search` against UHGG `uhgp-90.faa` (4.8 GB, 170M+ bacterial gut proteins, 289 232 genomes)
**Parameters**: sensitivity `-s 7.5`, e-value `≤ 10` (very permissive), top 50 per query

## Summary

| Query | Length | Bacterial source | UHGG hits | Best gut homolog | Best % id | Interpretation |
|---|---|---|---|---|---|---|
| **#1 A0A919JMV3** | 114 aa | *Actinoplanes nipponensis* (soil) | **9 weak** | *Citrobacter portucalensis* (Proteobacteria) | **36.3%** at 88% qcov | Distant Ig-domain homologs as **repeats** inside large gut surface adhesins |
| **#2 A0A1L7CFB1** | 277 aa | *Corynebacterium aquilae* (host respiratory) | **0** | — | — | **No detectable human gut homolog at any threshold** |

---

## A0A919JMV3 — Top 9 UHGG hits

| # | Cluster Rep | % id | aln len | e-value | qcov | tcov | Phylum | Genus / Species |
|---|---|---|---|---|---|---|---|---|
| 1 | MGYG000001705_01184 | **36.3%** | 103 | **8.5e-3** | 88% | 3% | Proteobacteria | *Citrobacter portucalensis* |
| 2 | MGYG000045925_02455 | 36.3% | 103 | 8.5e-3 | 88% | 3% | Proteobacteria | *Citrobacter portucalensis* (sister genome) |
| 3 | MGYG000001445_03342 | 35.7% | 70 | 3.0e-2 | 61% | 4% | Proteobacteria | *Cedecea davisae* |
| 4 | MGYG000104746_03321 | 34.0% | 85 | 4.0e-2 | 69% | 2% | Proteobacteria | *Enterobacter cancerogenus* |
| 5 | MGYG000001535_04011 | 36.6% | 100 | 2.6e-1 | 88% | 26% | Firmicutes | *Paenibacillus phocaensis* |
| 6 | MGYG000060310_03746 | 42.0% | 50 | 3.2e0 | 44% | 6% | **Bacteroidota** | ***Parabacteroides gordonii*** |
| 7 | MGYG000166372_03589 | 32.3% | 65 | 4.3e0 | 57% | 2% | Proteobacteria | *Citrobacter youngae* |
| 8 | MGYG000229879_02067 | 29.6% | 101 | 8.0e0 | 87% | 3% | Proteobacteria | *Enterobacter ludwigii* |
| 9 | MGYG000280937_01737 | 59.2% | 27 | 8.0e0 | 24% | 2% | Actinobacteriota | *Bifidobacterium gallinarum* (noise, qcov 24%) |

**Significant hits** (e ≤ 0.3, qcov ≥ 60%): rows 1-5 (5 hits).
**Hit lengths**: all 9 UHGG hits are LARGE proteins (352-4010 aa). A0A919JMV3 (114 aa) matches a **small Ig-like domain** embedded as a **repeat unit** inside multi-domain bacterial surface adhesins (typical of "Big domain" or fimbrial Ig-fold repeats).

| Hit | UHGG protein length | % of UHGG protein covered by 114-aa query |
|---|---|---|
| MGYG000001705_01184 | 3729 aa | 2.8% |
| MGYG000045925_02455 | 3736 aa | 2.8% |
| MGYG000001445_03342 | 1706 aa | 4.1% |
| MGYG000104746_03321 | 4010 aa | 2.1% |
| MGYG000001535_04011 | 352 aa | 25.6% |

→ A0A919JMV3 looks like a **standalone Ig domain** in *Actinoplanes*, whereas in gut bacteria the same fold appears as **internal Ig repeats inside giant cell-surface adhesins**.

**FASTA**: all 9 full sequences in [results/stage4/homologs/A0A919JMV3_homologs.fasta](results/stage4/homologs/A0A919JMV3_homologs.fasta).

---

## A0A1L7CFB1 — Top UHGG hits

**ZERO hits** at any threshold tested (sensitivity 7.5, e-value ≤ 10).

Even relaxed settings find no match for the 277-aa *Corynebacterium aquilae* TM+Ig protein in any of 289 232 UHGG genomes (170M+ proteins).

This includes ZERO hits from gut *Corynebacterium* species. The closest matches were below the e-value cap.

---

## Interpretation for wet lab

### A0A919JMV3 ↔ gut bacterial homologs

| Strategy | Pros | Cons |
|---|---|---|
| **Use A0A919JMV3 as-is** (soil *Actinoplanes*) | Has the AF3+Boltz evidence; standalone 114-aa easy to express | Not from gut → project hypothesis weakened |
| **Substitute with *Citrobacter portucalensis* Big-domain** (MGYG000001705_01184, top hit) | True gut Enterobacteriaceae; PD-1 binding may be conserved at 36% id | (a) need to identify which exact ~100-aa Ig repeat in the 3729-aa protein matches; (b) no AF3 validation; (c) PD-1 binding NOT guaranteed at 36% id — could be different mode |
| **Both** (parallel SPR/BLI) | Comprehensive; if Citrobacter version also binds, evidence is stronger for "PD-L1 mimicry in gut" | More effort |

### A0A1L7CFB1 ↔ no gut homologs found

This protein is **specific to non-gut Corynebacterium**. For the project's gut-mimicry hypothesis, this candidate is:
- ✓ Still a valid PD-L1 mimicry candidate (it has 2-tool agreement at ipTM 0.7+)
- ✗ NOT a gut commensal-derived candidate; cannot directly support "gut bacteria evolved PD-L1 mimicry"
- ⚠ Worth documenting as "**convergent evolution outside gut**" — informative but tangential to project main thesis

### Recommendation

- **A0A919JMV3**: cherry-pick the ~100 aa Ig domain in MGYG000001705_01184 (*Citrobacter portucalensis*) that aligns to our query, run AF3 web on `PD-1 + Citrobacter_Ig_domain` to verify gut-version binding. If it confirms (ipTM ≥ 0.6), wet lab tests the *Citrobacter* version (gut origin) PLUS the *Actinoplanes* version as control.
- **A0A1L7CFB1**: include in wet lab but **frame as a "convergent evolution" exemplar**, not a gut isolate. May still be informative for mechanism.
