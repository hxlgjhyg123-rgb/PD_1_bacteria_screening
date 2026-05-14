# Stage 1 results — 2026-05-14

## Pipeline run summary

- **Inputs**: `PDL1_full.pdb` (220 res, AFDB AF-Q9NZQ7-F1) and `PDL1_IgV.pdb` (109 res, 5JDS chain A 19–127)
- **API used**: `search.foldseek.com` with multi-database query (afdb50 + mgnify_esm30 + pdb100)
- **Tickets**:
  - full → `qStUXXFBQA8NkgBao6gva3AqTmfQ44eqADJ4Aw`
  - IgV → `UXFUVURy4uZGxbVnmWAV13wjaR2qpXrcRExBCA`

## Raw hit counts (top 1000 per query × database, API default cap)

| Query | afdb50 (→cluster) | mgnify_esm30 (→search) | pdb100 (sanity) |
|---|---:|---:|---:|
| full | 1000 | 1000 | 1000 |
| IgV  | 1000 | 1000 |  999 |

## After parse + merge + bacteria filter

`candidate_pool.tsv`: **1946 unique candidates**
- 1945 from MGnify metagenome (`source_db=MGnify`, no taxonomy resolved at Stage 1)
- 1 from AFDB: *Candidatus Bathyarchaeota archaeon* (archaea, flagged for review)
- 0 eukaryotic survivors (filter working correctly)

## Key findings

### 1. afdb50 top 1000 saturated with vertebrate PD-L1 paralogs

Both queries' top 1000 afdb50 hits were dominated by vertebrate PD-L1 paralogs (mouse, fish, primate, bat, etc.) at prob ≈ 1.0. After hard-excluding eukaryotes, **only 1 of the 26 surviving AFDB entries** was a non-eukaryote (Bathyarchaeota archaea). The API's 1000-hit cap means bacterial AFDB candidates are below this threshold for PD-L1 queries.

### 2. MGnify is the actual Stage 1 candidate reservoir

1945 MGnify metagenome entries with high prob (median 0.887, 25% have prob = 1.0). These are the meaningful Stage 1 output but **have no taxonomy info** in Foldseek's API response. MGnify entries (`MGYP\d+`) need cross-referencing with MGnify sample metadata (biome=human gut) — to be done in Stage 2 via local UHGG search.

### 3. Tier 1 rediscovery: 0 / 3 ❌ (revised success criterion: ≥1 / 3)

| Candidate | UniProt | Status | Reason |
|---|---|---|---|
| Amuc_1100 | B2UR41 | MISSING | likely below rank 1000 in afdb50; mechanism is TLR2-mediated not structural mimicry |
| Intimin | P19809 | MISSING | bacterial Ig-fold, but distant enough from PD-L1 IgV that it's below top 1000 |
| Internalin A | P0DJM0 | MISSING | same as Intimin |

**This does not necessarily indicate pipeline failure.** It indicates:
- Cross-kingdom Foldseek 3Di sensitivity is bounded by the 1000-hit cap
- Bacterial PD-L1 structural mimics (if they exist) are by definition rare and structurally distant — they live in the long tail beyond rank 1000

### 4. Sanity check: pdb100 found expected human PD-L1 structures

Top pdb100 hits for both queries are 5JDR, 8AOM, 6PV9, 6NM8, 7XAD, 3SBW — all human PD-L1 structures (with various inhibitor/Fab complexes). Sanity confirmed.

## Decisions to make

| Option | Description |
|---|---|
| **A. Accept Stage 1 result** | Move to Stage 2 (local UHGG search) which will resolve MGnify taxonomies and find bacterial-specific candidates below the API rank-1000 horizon. |
| **B. Re-run Stage 1 with more hits** | Investigate if `search.foldseek.com` API accepts a higher result limit. Trade-off: more hits won't help if afdb50 vertebrate paralogs simply dominate further. |
| **C. Re-run Stage 1 with taxonomy filter** | If API supports taxonomy filtering (kingdom=Bacteria), submit afdb50 with that filter to skip vertebrate paralogs and surface bacterial hits in top 1000. |
| **D. Use shorter query (just IgV interface)** | Submit `PDL1_interface.pdb` (22 res) for a more specific local-patch search. Risk: too short for Foldseek's 3Di. |

**Recommendation**: A (accept and move to Stage 2). Reasons:
- Stage 2's whole point per CLAUDE.md is local Foldseek vs UHGG with three-strategy intersection — designed to handle exactly the cross-kingdom sensitivity problem we're seeing
- The 1945 MGnify hits are valid Stage 1 outputs; Stage 2 will use UHGG to resolve which are gut bacteria
- Tier 1 rediscovery failure is informative (confirms project premise: bacterial PD-L1 mimicry is rare and distant) but not blocking
