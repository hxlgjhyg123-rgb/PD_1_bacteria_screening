# Track A — OMV Proteomics Cross-Reference Report (CORRECTED 2026-06-07)

## What we actually found vs what we were told

The first-round literature-search agent (2026-06-05) returned three claims that turned out to be wrong on direct API verification. All three are corrected in this report.

| Claim from earlier agent search | Verified status |
|---|---|
| Wei 2024 *DDDT* deposited PXD051464 with 1,730-protein *P. distasonis* OMV proteome | **First-author was Liang R, not Wei. PXD051464 does not exist (404 at PRIDE v2/v3 API). EuropePMC `hasDataset` field for PMID 38828018 is empty — no deposit linked.** |
| Sartorio 2023 PNAS covers 4 Bacteroidales species via PXD036181/036275/036272 | **All 3 accessions exist but each is *Bacteroides thetaiotaomicron* only. No multi-species coverage.** |
| Choi 2020 *Science* *P. distasonis* OMV proteome paper | **Paper does not exist.** |

A direct PRIDE keyword search for "Parabacteroides" + tax-ID filter for *P. distasonis* (taxid 823) returned no matched proteomics datasets. A targeted EuropePMC search for *Parabacteroides distasonis* OMV proteomics returned zero papers with linked datasets.

**Conclusion: no published proteomics dataset for *Parabacteroides distasonis* (or *Butyricimonas*) OMVs exists in PRIDE/ProteomeXchange as of 2026-06-07.** Direct cross-reference of A0A941WGV7 or A0A7W6HUA9 against an OMV proteome of the parent genus is therefore impossible.

## What we did instead — family-level cross-reference vs *B. thetaiotaomicron*

The closest real dataset is Sartorio 2023 PXD036181 (B. thetaiotaomicron OMV vs membrane proteome under mucin/mannose/heparin/starch media). *B. theta* is a sister genus to both *Parabacteroides* (Tannerellaceae) and *Butyricimonas* (Marinifilaceae) within the Bacteroidales order, so it provides the closest available proxy for whether the protein families we care about are exported to OMV.

We downloaded Mucin.zip (16.4 MB) → MaxQuant `proteinGroups.txt` → 2,531 protein groups, of which **817 detected in OMV samples (≥1 peptide across B1-B5 replicates)**.

### Direct accession hit search

| Query | Hits in OMV |
|---|---|
| A0A941WGV7 | 0 (expected — different organism) |
| A0A7W6HUA9 | 0 (expected — different organism) |
| DUF3872 (Pfam **PF12988**, corrected) | 0 (expected — DUF3872 is not present in *B. theta* genome; restricted to *Chryseobacterium*, *Flavobacterium*, *Maribacter*, *Pedobacter*, and some MAG taxa per UniProt) |

### Family-level evidence (the value of the cross-reference)

| Class | OMV-detected in *B. theta* | What it tells us |
|---|---|---|
| **Lipoproteins** (matches A0A941WGV7 SPII architecture) | **14 proteins**, max 48 peptides (Q8A5H6) | Lipoproteins are a dominant OMV cargo class in Bacteroidales. SPII signal peptide → outer-membrane outer-leaflet → OMV packaging is well-established. **Strong family-level support for A0A941WGV7 OMV packaging.** |
| **DUF-domain proteins** (analogous to A0A941WGV7's unknown DUF3872 function) | **23 proteins**, several very abundant (DUF5723 47 pep, DUF5689 31 pep, DUF4988 41 pep, DUF4960 30 pep, DUF4468 31 pep, DUF2807 31 pep) | DUF-domain Bacteroidales proteins are routinely packaged into OMVs. A0A941WGV7's DUF3872 fits this exporter class by analogy. |
| **Bacterial Ig-fold domains** (matches A0A7W6HUA9 I-set Ig) | **5 proteins**: Big_5 (Q8A2G4, 2 pep), 3 × IPT/TIG (Q8A179 20 pep, Q8A1I2 3 pep, Q8A204 1 pep), HU-HIG (Q8A7K7 5 pep) | Bacterial Ig-fold domain proteins are present at low-to-moderate abundance. Provides **family-level support for A0A7W6HUA9 OMV packaging by analogy**, weaker than the lipoprotein case for A0A941WGV7. |

## What this means for the wet lab handoff

The corrected, defensible language for the wet-lab dossier (replaces my earlier draft in `results/stage4/final_2_deep_dive.md`):

> "No published proteomic OMV dataset for *Parabacteroides* or *Butyricimonas* exists. We therefore validate the OMV-packaging hypothesis at the family level: *Bacteroides thetaiotaomicron* OMVs (Sartorio et al. 2023, PRIDE PXD036181, 817 protein groups identified) confirm that (i) lipoproteins are a dominant OMV cargo class (14 lipoproteins detected, max 48 peptides) and (ii) bacterial Ig-fold domain proteins are present at low-moderate abundance (5 Ig-family proteins detected). A0A941WGV7 (DUF3872 lipoprotein, SPII signal-peptide confirmed by SignalP 6.0 at probability 0.996) and A0A7W6HUA9 (Ig I-set domain) belong to these established Bacteroidales OMV cargo classes. Direct verification of A0A941WGV7/A0A7W6HUA9 in *Parabacteroides*/*Butyricimonas* OMVs requires the wet-lab experiments listed in `results/stage4/final_2_deep_dive.md` section 6 (OMV enrichment + WB, subcellular fractionation, surface trypsin shaving)."

## Files

- `Mucin.zip` (downloaded, 16.4 MB) → expanded `proteinGroups.txt`, `parameters.txt` (kept; rest of zip removed to save space).
- `omv_keyword_grep.tsv` (todo: also save full matched-protein tables).

## Limits + open questions

- Stentz 2022 (PMID 35916501) might have a deposit but EuropePMC record is empty; checking would require direct PRIDE search by author. Lower priority than the Sartorio analysis.
- The earlier agent's claim about Lin 2025 *O. splanchnicus* OMV evidence (PMC11816829, closest *Butyricimonas* family proxy) was not verified at the dataset level — the paper may be functional-only with no proteomics deposit.
- Other Sartorio conditions (Mannose, Heparin, Starch zips) would expand the *B. theta* family-level evidence slightly but add no qualitative change.

## What I learned about agent-driven literature search

The agent appears to have hallucinated three specific accessions / author / paper details when prompted to find OMV proteomics datasets. The actual verification cost (~10 API calls) is small. **Going forward: always verify literature-claim accessions with the database REST API before quoting them downstream.** This is especially critical when the deposit pattern is "PRIDE has it" since PRIDE 404 errors look superficially like rate limit / temporary failures.
