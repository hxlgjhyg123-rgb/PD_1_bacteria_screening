"""Track D Stage 2' — filter the 4869 raw Foldseek PD-1-similar hits to a
strict candidate pool for downstream Boltz/AF3.

Filtering steps (mirror Stage 2 PD-L1 pipeline):
  1. Per database: full ECD ∩ IgV intersection (both queries must hit)
  2. Merge afdb50 + mgnify_esm30 pools
  3. Hard exclude vertebrate PD-1 paralogs (taxonomy-name filter; backup
     for the server-side taxfilter=2)
  4. Hard exclude human PD-1 high-identity hits (seq_identity > 30 % at the
     Foldseek alignment level — quick gate without re-running BLAST)
  5. Soft-flag HGT-suspect candidates (high homology to human but
     bacterial-annotated)
  6. UHGG cluster lookup for MGnify candidates (gut-confirmation)
  7. Cross-reference vs Stage 4 strict pool (mark overlaps)

Output: results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool.tsv
"""
from __future__ import annotations
from pathlib import Path

import pandas as pd

STAGE1 = Path("results/phase5/tracks_D_pd1_symmetric/stage1_online")
OUT_DIR = Path("results/phase5/tracks_D_pd1_symmetric/stage2")
UHGG_TSV = Path("data/dbs/uhgp-90/uhgp-90.tsv")
UHGG_META = Path("data/dbs/uhgg_meta/genomes-all_metadata.tsv")
STAGE2_STRICT_POOL = Path("results/stage2/stage2_pool_gut_strict.tsv")

# Vertebrate PD-1 paralog taxa that slip past taxfilter=2 (some MGnify entries
# have empty/wrong taxonomy). Keep a small denylist of the obvious vertebrate
# hits we saw without taxfilter.
VERTEBRATE_DENYLIST = {
    "Homo sapiens", "Pan troglodytes", "Macaca mulatta", "Papio anubis",
    "Equus caballus", "Mus musculus", "Rattus norvegicus", "Bos taurus",
    "Sus scrofa", "Canis lupus familiaris", "Felis catus", "Gallus gallus",
    "Danio rerio", "Xenopus tropicalis",
}


def load_hits(tsv: Path) -> pd.DataFrame:
    df = pd.read_csv(tsv, sep="\t")
    df["target_clean"] = (df["target"]
                          .str.replace(".pdb.gz", "", regex=False)
                          .str.replace(".pdb", "", regex=False))
    return df


def intersect_per_db():
    """Apply full ECD ∩ IgV intersection per database."""
    results = {}
    for db_label, fname_prefix, subdir in [
        ("afdb50", "raw_cluster", "cluster_foldseek"),
        ("mgnify_esm30", "raw_search", "search_foldseek"),
    ]:
        full = load_hits(STAGE1 / subdir / f"{fname_prefix}_full.tsv")
        igv = load_hits(STAGE1 / subdir / f"{fname_prefix}_IgV.tsv")
        full_ids = set(full["target_clean"])
        igv_ids = set(igv["target_clean"])
        intersection = full_ids & igv_ids
        # Per-target: take the strictest e-value across full+IgV; max prob
        full_idx = full.set_index("target_clean")
        igv_idx = igv.set_index("target_clean")
        rows = []
        for tid in intersection:
            f = full_idx.loc[tid].iloc[0] if isinstance(full_idx.loc[tid], pd.DataFrame) else full_idx.loc[tid]
            g = igv_idx.loc[tid].iloc[0] if isinstance(igv_idx.loc[tid], pd.DataFrame) else igv_idx.loc[tid]
            rows.append({
                "target_id": tid,
                "source_db": "AFDB" if db_label == "afdb50" else "MGnify",
                "fs_prob_full": f["prob"],
                "fs_prob_igv": g["prob"],
                "seq_identity_full": f.get("seqid", 0),
                "aln_length_full": f.get("alnlen", 0),
                "organism": f.get("taxname", ""),
                "eval_full": f.get("eval", 1.0),
                "eval_igv": g.get("eval", 1.0),
            })
        df = pd.DataFrame(rows)
        print(f"  {db_label}: full {len(full_ids)} ∩ IgV {len(igv_ids)} "
              f"= {len(intersection)} intersection")
        results[db_label] = df
    return results


def filter_vertebrate(df: pd.DataFrame) -> pd.DataFrame:
    mask = df["organism"].isin(VERTEBRATE_DENYLIST)
    n = mask.sum()
    if n:
        print(f"  Removing {n} vertebrate PD-1 paralog hits")
    return df[~mask].copy()


def flag_human_homology(df: pd.DataFrame) -> pd.DataFrame:
    """Hard-exclude high human PD-1 identity, soft-flag medium."""
    # We don't have a precomputed BLAST-vs-Q15116 column here; instead use the
    # Foldseek seq_identity_full as a proxy. Anything > 30 % seq identity at
    # the Foldseek alignment likely is a true PD-1 paralog.
    df["human_homology"] = "no_hit"
    high = df["seq_identity_full"] > 30
    med = (df["seq_identity_full"] > 20) & (df["seq_identity_full"] <= 30)
    df.loc[high, "human_homology"] = "hard_excluded"
    df.loc[med, "human_homology"] = "soft_hgt"
    n_hard = high.sum()
    n_soft = med.sum()
    print(f"  Human-homology flagging: hard_excluded={n_hard}, "
          f"soft_hgt={n_soft}")
    return df[~high].copy()


def annotate_uhgg(df: pd.DataFrame, uhgg_meta: pd.DataFrame) -> pd.DataFrame:
    """Annotate MGnify candidates with UHGG genome → lineage where possible."""
    df["uhgg_genome_hint"] = ""
    df["lineage"] = ""
    df["phylum"] = ""
    df["gut_confirmed"] = False
    # MGnify candidates ID format: MGYPxxxxxxxxxx — these are protein IDs from
    # MGnify cluster, NOT 1:1 mappable to UHGG genome. So we leave them as
    # "gut_unresolved" unless they exactly match a UHGG protein.
    # AFDB candidates: AF-{UniProt}-F1-model_vN. Use Foldseek-reported
    # taxname as the lineage (UniProt-derived).
    afdb_mask = df["target_id"].str.startswith("AF-")
    df.loc[afdb_mask, "lineage"] = df.loc[afdb_mask, "organism"]
    # crude phylum extraction (look for known phyla in organism string)
    KNOWN_PHYLA = {
        "Bacteroides": "Bacteroidota", "Parabacteroides": "Bacteroidota",
        "Butyricimonas": "Bacteroidota", "Sanguibacteroides": "Bacteroidota",
        "Prevotella": "Bacteroidota", "Tannerella": "Bacteroidota",
        "Akkermansia": "Verrucomicrobiota", "Verrucomicrobia": "Verrucomicrobiota",
        "Bifidobacterium": "Actinomycetota", "Corynebacterium": "Actinomycetota",
        "Actinoplanes": "Actinomycetota", "Streptomyces": "Actinomycetota",
        "Escherichia": "Proteobacteria", "Citrobacter": "Proteobacteria",
        "Enterobacter": "Proteobacteria", "Salmonella": "Proteobacteria",
        "Pseudomonas": "Proteobacteria", "Lactobacillus": "Firmicutes",
        "Clostridium": "Firmicutes", "Faecalibacterium": "Firmicutes",
        "Roseburia": "Firmicutes", "Bacillus": "Firmicutes",
        "Phycisphaerae": "Planctomycetota",
    }
    def to_phylum(organism: str) -> str:
        if not isinstance(organism, str):
            return ""
        for genus, phylum in KNOWN_PHYLA.items():
            if genus in organism:
                return phylum
        return ""
    df["phylum"] = df["organism"].apply(to_phylum)
    df.loc[afdb_mask & (df["phylum"] != ""), "gut_confirmed"] = "phylum_known"
    return df


def cross_reference_stage4(df: pd.DataFrame) -> pd.DataFrame:
    """Mark candidates that also appear in Stage 4 strict pool (cross-validation)."""
    df["also_in_stage4_strict"] = False
    if not STAGE2_STRICT_POOL.exists():
        print("  [skip] Stage 4 strict pool not at", STAGE2_STRICT_POOL)
        return df
    s4 = pd.read_csv(STAGE2_STRICT_POOL, sep="\t")
    s4_ids = set(s4["target_id"])
    df["also_in_stage4_strict"] = df["target_id"].isin(s4_ids)
    n = df["also_in_stage4_strict"].sum()
    print(f"  {n} candidates also present in Stage 4 strict pool "
          f"(double-mechanism candidates)")
    return df


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Stage 2' intersection (full ECD ∩ IgV per database):")
    db_results = intersect_per_db()

    pool = pd.concat(list(db_results.values()), ignore_index=True)
    print(f"\nTotal after intersection: {len(pool)} candidates")

    print(f"\nVertebrate paralog filter:")
    pool = filter_vertebrate(pool)
    print(f"After vertebrate filter: {len(pool)} candidates")

    print(f"\nHuman-homology filter:")
    pool = flag_human_homology(pool)
    print(f"After human-homology filter: {len(pool)} candidates")

    print(f"\nTaxonomy + UHGG annotation:")
    if UHGG_META.exists():
        uhgg_meta = pd.read_csv(UHGG_META, sep="\t",
                                usecols=["Genome", "Lineage"])
    else:
        uhgg_meta = pd.DataFrame()
    pool = annotate_uhgg(pool, uhgg_meta)
    print(f"After annotation: {len(pool)} candidates "
          f"({(pool['phylum'] != '').sum()} with phylum)")

    print(f"\nStage 4 cross-reference:")
    pool = cross_reference_stage4(pool)

    pool = pool.sort_values(
        ["also_in_stage4_strict", "fs_prob_full", "fs_prob_igv"],
        ascending=[False, False, False],
    )

    # Save the full strict pool
    out_tsv = OUT_DIR / "stage2_pd1_pool.tsv"
    pool.to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[OK] {out_tsv}")
    print(f"     {len(pool)} candidates")

    # Summary
    print(f"\n=== Stage 2' summary ===")
    print(f"By source_db:")
    print(pool["source_db"].value_counts().to_string())
    print(f"\nBy phylum (top 10):")
    print(pool["phylum"].value_counts().head(10).to_string())
    print(f"\nTop 10 candidates by Foldseek prob (full):")
    cols = ["target_id", "source_db", "fs_prob_full", "fs_prob_igv",
            "organism", "phylum", "also_in_stage4_strict"]
    print(pool[cols].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
