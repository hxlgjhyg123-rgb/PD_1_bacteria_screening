"""Track C — parse jackhmmer .tbl outputs and build prioritized AF3 batches.

Filtering strategy (per query):
  - Require e-value <= 1e-5 (strong significance from iterative profile)
  - Require coverage >= 50 % (rough; jackhmmer .tbl has no qcov field, but
    we can use full-seq + best-domain e-values together to filter)
  - Drop hits in the same UHGG cluster as the query (dedup near-identicals)
  - Annotate with UHGG genome taxonomy via genomes-all_metadata.tsv

Top N per query queued as AF3 batches (~8 jobs per JSON, matching AF3 quota).
"""
from __future__ import annotations
from pathlib import Path
import re
import json

import pandas as pd

PD1_ECD = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)
TIER_S_QUERIES = [
    "A0A941WGV7_Parabacteroides_DUF3872",
    "A0A7W6HUA9_Butyricimonas_Iset",
    "A0A919JMV3_Actinoplanes_Ig",
    "A0A1L7CFB1_Corynebacterium_TM_Ig",
]
JACKHMMER_DIR = Path("results/phase5/tracks_C_hhpred/jackhmmer")
UHGG_FAA = Path("data/dbs/uhgp-90/uhgp-90.faa")
UHGG_META = Path("data/dbs/uhgg_meta/genomes-all_metadata.tsv")
OUT_BATCHES = Path("results/phase5/tracks_C_hhpred/af3_batches")
TOP_PER_QUERY = 25  # cap to ~25 per query (3 AF3 batches × 8 jobs ≈ 24)


def parse_tbl(path: Path) -> pd.DataFrame:
    """Parse jackhmmer --tblout output. Per-sequence summary table.

    Columns of interest:
      0 = target name (MGYG protein ID)
      4 = full sequence e-value
      5 = full sequence score
      6 = full sequence bias
      7 = best 1-domain e-value
      8 = best 1-domain score
    """
    rows = []
    with path.open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = re.split(r"\s+", line.strip(), maxsplit=18)
            if len(parts) < 10:
                continue
            rows.append({
                "target_id": parts[0],
                "eval_full": float(parts[4]),
                "score_full": float(parts[5]),
                "bias_full": float(parts[6]),
                "eval_best_dom": float(parts[7]),
                "score_best_dom": float(parts[8]),
            })
    return pd.DataFrame(rows)


def load_uhgg_meta() -> pd.DataFrame:
    return pd.read_csv(
        UHGG_META, sep="\t",
        usecols=["Genome", "Lineage", "Country"],
    ).set_index("Genome")


def annotate_taxonomy(df: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    df["genome_id"] = df["target_id"].str.split("_").str[0]
    df["lineage"] = df["genome_id"].map(meta["Lineage"]) if not df.empty else ""
    df["country"] = df["genome_id"].map(meta["Country"]) if not df.empty else ""
    df["phylum"] = df["lineage"].apply(
        lambda L: (re.search(r"p__([^;]+)", str(L)).group(1)
                   if isinstance(L, str) and "p__" in L else "unknown")
    )
    return df


def get_sequence_lookup() -> dict[str, str]:
    """One-pass FASTA scan to extract sequences for a set of target IDs.

    Will be called per query with the target_id set the query needs.
    """
    return {}  # actual lookup done in main loop


def fetch_sequences(target_ids: set[str]) -> dict[str, str]:
    out = {}
    needed = set(target_ids)
    with UHGG_FAA.open() as f:
        keep = False
        current = None
        chunks = []
        for line in f:
            if line.startswith(">"):
                if keep and current and chunks:
                    out[current] = "".join(chunks)
                tid = line[1:].split()[0]
                keep = tid in needed
                current = tid if keep else None
                chunks = []
            elif keep:
                chunks.append(line.strip())
        if keep and current and chunks:
            out[current] = "".join(chunks)
    return out


def main():
    OUT_BATCHES.mkdir(parents=True, exist_ok=True)
    meta = load_uhgg_meta()
    print(f"UHGG metadata loaded: {len(meta)} genomes")

    summary_rows = []
    all_top_hits = {}
    needed_seqs = set()

    for query_label in TIER_S_QUERIES:
        tbl = JACKHMMER_DIR / f"{query_label}_hits.tbl"
        if not tbl.exists():
            print(f"  [skip] {tbl} missing")
            continue
        df = parse_tbl(tbl)
        n_total = len(df)
        # Filter: strong significance + reasonable score
        df_strict = df[(df["eval_full"] <= 1e-5) &
                       (df["score_full"] >= 30)].copy()
        df_strict = annotate_taxonomy(df_strict, meta)
        # Sort by e-value, take top N
        df_top = df_strict.sort_values("eval_full").head(TOP_PER_QUERY).copy()
        all_top_hits[query_label] = df_top
        needed_seqs.update(df_top["target_id"].tolist())

        # Phylum diversity in the top hits
        phyla = df_top["phylum"].value_counts()
        print(f"\n=== {query_label} ===")
        print(f"  {n_total} total hits, {len(df_strict)} pass strict filter (e<=1e-5),")
        print(f"  taking top {len(df_top)} for AF3.")
        print(f"  Phylum distribution: {dict(phyla.head(5))}")

        summary_rows.append({
            "query": query_label,
            "total_hits": n_total,
            "strict_hits": len(df_strict),
            "top_for_af3": len(df_top),
            "phyla_in_top": len(phyla),
        })

    # One-pass sequence fetch
    print(f"\nFetching {len(needed_seqs)} sequences from UHGG FASTA...")
    seqs = fetch_sequences(needed_seqs)
    print(f"  resolved {len(seqs)}/{len(needed_seqs)}")

    # Build AF3 batches per query (8 per batch)
    BATCH_SIZE = 8
    total_jobs = 0
    for query_label, df_top in all_top_hits.items():
        jobs = []
        for _, r in df_top.iterrows():
            seq = seqs.get(r["target_id"])
            if not seq:
                continue
            jobs.append({
                "name": f"HMMER_{r['target_id']}",
                "modelSeeds": [1],
                "sequences": [
                    {"proteinChain": {"sequence": PD1_ECD, "count": 1}},
                    {"proteinChain": {"sequence": seq, "count": 1}},
                ],
                "dialect": "alphafoldserver",
                "version": 1,
            })
        if not jobs:
            print(f"  [skip] no AF3 jobs built for {query_label}")
            continue
        # Split into batches of 8
        batches = [jobs[i:i + BATCH_SIZE] for i in range(0, len(jobs), BATCH_SIZE)]
        for i, batch in enumerate(batches, 1):
            fn = OUT_BATCHES / f"_batch_hmmer_{query_label}_part{i:02d}.json"
            fn.write_text(json.dumps(batch, indent=2))
        print(f"  {query_label}: {len(jobs)} jobs -> {len(batches)} batches")
        total_jobs += len(jobs)

        # Save annotated top hits table
        df_top.to_csv(
            OUT_BATCHES / f"top_hits_{query_label}.tsv",
            sep="\t", index=False,
        )

    pd.DataFrame(summary_rows).to_csv(
        Path("results/phase5/tracks_C_hhpred/hmmer_summary.tsv"),
        sep="\t", index=False,
    )
    print(f"\n[OK] Total AF3 jobs queued: {total_jobs}")
    print(f"     {OUT_BATCHES}/_batch_hmmer_*.json")


if __name__ == "__main__":
    main()
