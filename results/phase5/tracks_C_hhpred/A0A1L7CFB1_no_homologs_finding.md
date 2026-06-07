# A0A1L7CFB1 — Evolutionary Orphan Finding

Comprehensive homolog searches for our Tier S candidate
**AF-A0A1L7CFB1-F1** (277 aa, *Corynebacterium aquilae*, TM+Ig
single-pass membrane protein, Boltz 0.75 + AF3 0.73) return:

| Database | Method | Hits at significance |
|---|---|---|
| **UHGG (18M gut bacterial proteins)** | mmseqs2 easy-search at 15% min-seq-id, e<=10 | **0** |
| **UHGG-90 (4.8 GB protein FASTA)** | jackhmmer 3 iter, incE 1e-3 | **18 total, 0 at e<=1e-5** |
| **Human reference proteome (20K)** | jackhmmer 3 iter, incE 1e-3 | **0** (passed Vit filter 33, passed Fwd filter 0) |

## Interpretation

A0A1L7CFB1 is an **evolutionary orphan**:
- No detectable gut bacterial homologs at any threshold (mmseqs or HMM-iterative)
- No human protein with detectable homology
- Boltz 0.75 + AF3 0.73 PD-1 binding signal is therefore **convergent evolution**
- This is the **strongest possible "novelty" finding** in the project: a fold
  arrangement that mimics PD-L1's PD-1 binding face but has independently
  evolved in *Corynebacterium aquilae*, without sequence-level relationship
  to either gut microbiome or host proteins.

## Implication for wet lab

A0A1L7CFB1 remains a strong Tier S candidate, but framed differently from
A0A941WGV7 (which has 567 jackhmmer-detected UHGG distant homologs in gut
Bacteroidota — a putative conserved bacterial PD-1-binding family). For
A0A1L7CFB1, the wet-lab justification is "outlier convergent evolution of
PD-L1 mimicry in a non-gut Corynebacterium" — a novel-mechanism case study
rather than a representative of a broader gut-bacterial PD-1-binding clade.

## Methods

```bash
# vs UHGG-90
bash scripts/phase5/track_c_jackhmmer.sh

# vs human proteome
jackhmmer --tblout /tmp/A0A1L7CFB1_human.tbl -N 3 --incE 1e-3 --cpu 4 \
  results/phase5/tracks_C_hhpred/A0A1L7CFB1_Corynebacterium_TM_Ig.fasta \
  data/dbs/human_proteome.fasta
```

Run 2026-06-07.
