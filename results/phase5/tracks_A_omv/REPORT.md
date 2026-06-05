# Track A — OMV Proteomics Literature Search

Search executed 2026-06-05 to identify published outer-membrane-vesicle (OMV) proteomes that may provide direct experimental evidence A0A941WGV7 (Parabacteroides sp.) and A0A7W6HUA9 (Butyricimonas faecihominis) are exported to the gut lumen.

## Headline findings

- **For A0A941WGV7 (Parabacteroides sp., DUF3872)**: Wei 2024 PRIDE deposit **PXD051464** is the primary target. Sartorio 2023 PNAS PXD036181/036275/036272 (4 Bacteroidales species) is the secondary target. The previously assumed "Choi 2020 Science" citation **does not exist** — drop from the project.
- **For A0A7W6HUA9 (Butyricimonas faecihominis, Ig I-set)**: **No published genus-specific OMV proteome exists**. Best proxies: family-level Odoribacteraceae (Lin 2025 PMC11816829, *O. splanchnicus* EVs) and reanalysis of mixed-microbiota fecal MS datasets (Tulkens 2019, Stentz 2022).
- 10 papers identified; PRIDE-deposited datasets allow direct cross-reference.

## Top 3 datasets to pull supplementary materials from

| Priority | Paper | Dataset | What to look for |
|---|---|---|---|
| **1** | Wei 2024 *Drug Des Devel Ther* PMID 38828018 | [PRIDE PXD051464](https://www.ebi.ac.uk/pride/archive/projects/PXD051464) — *P. distasonis* OMV, 1730 proteins | Direct search for A0A941WGV7. Grep "DUF3872" in protein list. |
| **2** | Sartorio 2023 *PNAS* PMID 37364113 | [PRIDE PXD036181/036275/036272](https://www.ebi.ac.uk/pride/archive/projects/PXD036181) — 4 Bacteroidales species OMV | Family-level baseline. If DUF3872 or I-set proteins appear in any of 4 species → mechanism evidence. |
| **3** | Stentz/Carding 2022 *AEM* PMID 35916501 | [Table S2](https://journals.asm.org/doi/10.1128/aem.00533-22) — 2047 proteins from in vivo *B. theta* OMVs | In vivo evidence proves export pathway exists in gut conditions. |

## Full paper list

| # | Citation | Species/Strain | Year | PMID | Supp data | A0A941WGV7? | A0A7W6HUA9? |
|---|---|---|---|---|---|---|---|
| 1 | Elhenawy *mBio* | *B. fragilis*, *B. thetaiotaomicron* | 2014 | 24618254 | Tables S1-S4 | family proxy | family proxy |
| 2 | Valguarnera *mSphere* | *B. thetaiotaomicron* | 2018 | 30404931 | Table S1 (UniProt UP000001414) | family proxy | family proxy |
| 3 | Zakharzhevskaya *Sci Rep* | *B. fragilis* ETBF + NTBF | 2017 | 28694488 | PMC5503946 | — | — |
| 4 | Stentz/Carding *AEM* | *B. theta* in mouse GI | 2022 | 35916501 | Table S2 | family proxy + in vivo | family proxy + in vivo |
| 5 | Sartorio *PNAS* | *B. theta*, *B. ovatus*, *B. fragilis*, *P. vulgatus* | 2023 | 37364113 | PRIDE PXD036181/036275/036272 | family proxy | family proxy |
| **6** | **Wei *DDDT*** | ***P. distasonis*** | 2024 | 38828018 | **PRIDE PXD051464** | **DIRECT** | — |
| 7 | Tulkens *J Proteomics Bioinform* | 11-species community + 95+ human stool | 2019 | 31057293 | Tables S1-S4 (S3=746, S4=944 proteins) | possible direct | possible direct |
| **8** | **Lin *Mol Med*** | ***O. splanchnicus*** EVs | 2025 | PMC11816829 | check for deposit | — | **closest family proxy** |
| 9 | Lucke *Front Immunol* | *B. fragilis* OMVs | 2022 | PMC9592552 | proteome list | — | — |
| 10 | Lucchetti *IJMS* | mouse GI mixed microbiota EVs | 2025 | DOI 10.3390/ijms26094080 | yes | possible (community-wide) | possible (community-wide) |

## What does NOT exist

- **No "Choi 2020 Science"** paper on *P. distasonis* OMVs. The earlier project assumption was incorrect; remove from documentation.
- **No published *Butyricimonas* OMV proteome** (any species: *B. virosa*, *B. faecihominis*, *B. paravirosa*, *B. synergistica*).
- No "DUF3872" mention in any Bacteroidetes OMV paper abstract or main text. **Cross-reference is only possible at the supplementary-table level**.

## Concrete next steps

### Option 1 — User-actionable now (no compute)

Visit PRIDE PXD051464 (Wei 2024 *P. distasonis* OMV) and **manually search for A0A941WGV7** in the protein list. If the project ID does not appear in PRIDE, BLAST the A0A941WGV7 sequence against the deposited FASTA file (PRIDE provides downloadable protein FASTAs per project).

### Option 2 — Scripted lookup (~30 min)

Run `scripts/phase5/cross_reference_omv.py` (template generated in this directory) which:
1. Downloads PRIDE PXD051464 protein FASTA via PRIDE REST API
2. Runs mmseqs2 search of A0A941WGV7 + A0A7W6HUA9 + all Tier 2 candidates against it
3. Outputs `omv_hits.tsv` annotating each candidate with PRIDE peptide evidence

### Option 3 — Reanalyze raw MS data (~days)

If protein-level deposit is incomplete, download raw MS files from PRIDE PXD051464 (or PXD036181/036275/036272 for Sartorio), reanalyze with MaxQuant/FragPipe against custom UniProt + UHGG database, identify A0A941WGV7-mapping peptides. This is a 1-2 week effort; only worth doing if Options 1+2 return empty.

### Recommended sequence

1. Try Option 1 first (user manual search of PRIDE PXD051464). 5 minutes.
2. If empty, run Option 2 against PXD036181 + Stentz S2. 30 minutes.
3. If still empty, document "no positive OMV proteomics evidence; topology validation requires wet lab" — fall back on the OMV enrichment + WB experiments listed in `results/stage4/final_2_deep_dive.md` section 6.

## Honest framing of OMV evidence for A0A7W6HUA9

The literature gap for *Butyricimonas* OMV proteomics is real and substantial. For the wet-lab handoff:

- **Do not claim** "OMV-delivered" without direct experimental evidence.
- **Do claim** "family-level analogy: Bacteroidales are well-documented OM-vesiculators including the sister genus *Odoribacter splanchnicus* (Lin 2025); A0A7W6HUA9's topology ambiguity is consistent with OMV export, but requires wet-lab verification (OMV enrichment + WB of cultured *B. faecihominis*)."
- This is the most defensible language for paper/grant.
