# Tier 1 ground-truth selection — 2026-05-14

## Inclusion criteria (per spec §5.3)

- Bacterial or archaeal protein
- Published evidence of PD-L1 structural similarity, PD-1 modulation, or gut immune-checkpoint relevance, OR a verified bacterial Ig-fold protein useful as a cross-kingdom Foldseek detection control
- UniProt entry exists with retrievable structure (AFDB-predicted is fine)

## Key finding from literature scan

**Direct structural mimicry of PD-L1 by bacterial proteins has NOT been published as of 2026-05.** The closest published evidence is:

- Bacterial proteins that **modulate** PD-L1/PD-1 axis via host signaling (e.g., Amuc_1100 → TLR2 → downstream PD-L1 downregulation), not via direct mimicry
- Bacterial proteins that **induce** host PD-L1 expression (e.g., Fusobacterium nucleatum)
- T-cell epitope mimicry between gut bacterial peptides and tumor antigens (Lachnospiraceae flagellins) — orthogonal to PD-L1 structural mimicry

This is consistent with the project's novelty premise: a systematic structural screen for bacterial PD-L1 mimics has not been done. **Tier 1 cannot include "known PD-L1 mimics" because they do not exist in literature.**

## Revised Tier 1 strategy

The list serves a weaker but still useful function: **cross-kingdom Foldseek detection sanity check**. Two evidence types:

1. `immunomodulatory` — bacterial proteins with published PD-1 axis effects (Amuc_1100). Mechanism is not direct mimicry, so Foldseek hits are uncertain.
2. `ig_fold_control` — verified bacterial Ig-fold-containing proteins. PD-L1 IgV is an immunoglobulin domain; if Foldseek detects no Ig-fold-bearing bacterial proteins in the candidate pool, the cross-kingdom Foldseek sensitivity is too low and Stage 2 needs different parameters.

Pipeline interpretation:
- Amuc_1100 found → useful, but does not validate "structural mimic" hypothesis (mechanism likely TLR2)
- Amuc_1100 missing → not necessarily a failure; could mean Foldseek can't bridge kingdoms via 3Di OR that Amuc_1100 has no PD-L1-like structure
- Ig-fold controls (Intimin, InlA) missing → strong negative signal that cross-kingdom Foldseek sensitivity is inadequate, escalate to Stage 2 with stricter sensitivity settings or seed-extension MSA

## Selected candidates

### 1. Amuc_1100 — *Akkermansia muciniphila*

- **UniProt:** B2UR41 (TrEMBL, "Uncharacterized protein", gene = `Amuc_1100`)
- **Organism:** *Akkermansia muciniphila* ATCC BAA-835 / DSM 22959
- **Phylum:** Verrucomicrobiota
- **Citations:**
  - Plovier H et al. *Nat Med* 2017 (PMID 27892954) — "A purified membrane protein from Akkermansia muciniphila or the pasteurised bacterium..."
  - Routy B et al. *Science* 2018 (PMID 29097494) — linked Akkermansia abundance to anti-PD-1 efficacy
  - Wang L et al. *Microb Biotechnol* 2024 (PMID 39016683) — Amuc_1100 ↑CD8 T cells via JAK/STAT in lung adenocarcinoma
- **Evidence type:** `immunomodulatory` (TLR2-mediated, NOT direct PD-L1 mimicry)
- **expected_in_stage1:** uncertain
- **Rationale:** CLAUDE.md names this explicitly; literature confirms PD-1 axis relevance; mechanism is not structural mimicry so Foldseek recovery is genuinely uncertain.

### 2. Intimin — *Escherichia coli* O127:H6 (EPEC)

- **UniProt:** P19809 (reviewed, Swiss-Prot)
- **Gene:** `eae`
- **Organism:** *Escherichia coli* O127:H6 (strain E2348/69 EPEC)
- **Phylum:** Pseudomonadota
- **Citations:**
  - Luo Y et al. *Nature* 2000 (PMID 11017079) — crystal structure of intimin–Tir complex showing Ig-like domains (PDB 1F00)
- **Evidence type:** `ig_fold_control`
- **expected_in_stage1:** uncertain (true if Foldseek cross-kingdom IgV detection works at all)
- **Rationale:** intimin's C-terminal extracellular region contains three tandem Ig-like (Big_3) domains plus a C-type lectin domain. The Ig-like β-sandwich fold is shared with PD-L1's IgV domain. If 5JDS-vs-AFDB Foldseek can detect any Ig-fold homology across kingdoms, intimin's Ig domains should plausibly score above background.

### 3. Internalin A — *Listeria monocytogenes*

- **UniProt:** P0DJM0 (reviewed, Swiss-Prot)
- **Gene:** `inlA` (locus `lmo0433`)
- **Organism:** *Listeria monocytogenes* serovar 1/2a EGD-e
- **Phylum:** Bacillota
- **Citations:**
  - Schubert WD et al. *Cell* 2002 (PMID 12526809) — InlA–E-cadherin co-crystal (PDB 1O6S) shows Ig-like inter-repeat domains
- **Evidence type:** `ig_fold_control`
- **expected_in_stage1:** uncertain
- **Rationale:** InlA has LRR repeats flanked by Ig-like inter-repeat (IR) domain at C-terminus. The Ig-like IR domain provides another bacterial Ig-fold control with a different sub-fold flavor than intimin. Together with intimin, samples two phyla (Pseudomonadota + Bacillota) for cross-kingdom Foldseek validation.

## Deviation from plan

The plan said "4–6 candidates"; actual is 3. Rationale: literature does not support 4–6 honest entries. Padding with weak candidates would corrupt the sanity check. **Decision: ship with 3 entries; user can append more after Stage 1 produces real candidate pool and reveals gut bacterial proteins with surprising PD-L1 similarity.**

## Open items

- Verify whether B2UR41 (Amuc_1100) has an AFDB structure ID `AF-B2UR41-F1`. UniProt entry status is TrEMBL/unreviewed — some TrEMBL entries lack AFDB coverage. **If AFDB does not have this entry, Amuc_1100 cannot be found by Foldseek in-online Stage 1 at all, and the success criterion needs revision.** Verify by visiting `https://alphafold.ebi.ac.uk/entry/B2UR41` before relying on this for the rediscovery check.
