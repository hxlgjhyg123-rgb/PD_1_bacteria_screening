"""Stage 2 pipeline orchestrator: runs all 8 steps in sequence."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.stage2.download_structures import main as download_main
from scripts.stage2.build_foldseek_db import build_db
from scripts.stage2.run_foldseek_3strategy import run_3strategy
from scripts.stage2.run_tmalign import run_tmalign_batch
from scripts.stage2.filter_human_homology import (
    build_candidate_fasta,
    run_mmseqs_human_filter,
    apply_homology_labels,
    download_human_proteome,
)
from scripts.stage2.filter_uhgg import run_mmseqs_uhgg, apply_gut_confirmed
from scripts.stage2.merge_stage2_pool import merge_stage2_pool


def run_pipeline(config_path: Path = Path("config.yaml"), threads: int = 16) -> None:
    cfg = yaml.safe_load(config_path.read_text())
    s2 = cfg["stage2"]
    hcfg = cfg["human_homology_exclude"]
    refs_dir = Path(cfg["paths"]["refs_dir"])

    structures_dir = Path(s2["structures_dir"])
    db_dir = Path(s2["foldseek_db_dir"])
    hits_dir = Path(s2["foldseek_hits_dir"])
    tmalign_dir = Path(s2["tmalign_dir"])
    homology_dir = Path(s2["homology_dir"])
    uhgg_dir = Path(s2["uhgg_dir"])
    stage1_pool = Path("results/stage1_online/candidate_pool.tsv")
    human_fasta = Path(s2["human_proteome_fasta"])
    uhgg_fasta = Path(s2["uhgg_proteins_fasta"])

    # Step 1: Download structures
    print("\n[Step 1] Downloading candidate structures...")
    download_main(stage1_pool, structures_dir, Path(s2["download_failures"]))

    # Step 2: Build Foldseek DB
    print("\n[Step 2] Building Foldseek database...")
    db_prefix = build_db(structures_dir, db_dir, threads=threads)

    # Step 3+4: 3-strategy search + intersection
    print("\n[Step 3+4] Running 3-strategy Foldseek search + intersection...")
    intersection, prob_maps = run_3strategy(
        refs_dir=refs_dir,
        db_prefix=db_prefix,
        hits_dir=hits_dir,
        prob_min=s2["foldseek_prob_min"],
        mode=s2["intersection_mode"],
        threads=threads,
    )
    if len(intersection) < 30:
        print(f"\n[WARN] Only {len(intersection)} candidates passed 3-of-3 intersection.")
        print("  Consider relaxing to 2-of-3 mode in config.yaml (intersection_mode: '2of3').")

    # Step 5: TM-align scoring
    print("\n[Step 5] Running TM-align precise scoring...")
    tmalign_tsv = tmalign_dir / "tmalign_scores.tsv"
    run_tmalign_batch(
        intersection_tsv=hits_dir / "intersection.tsv",
        structures_dir=structures_dir,
        refs_dir=refs_dir,
        out_tsv=tmalign_tsv,
        tmalign_min=s2["tmalign_min"],
    )

    # Step 6: Human homology filter
    print("\n[Step 6] Running MMseqs2 human homology filter...")
    if not human_fasta.exists():
        print("  Downloading human proteome...")
        download_human_proteome(human_fasta)
    from pandas import read_csv
    survivors = read_csv(tmalign_tsv, sep="\t")["target_id"].tolist()
    candidates_fasta = homology_dir / "candidates_all.fasta"
    build_candidate_fasta(survivors, structures_dir, candidates_fasta)
    human_hits_tsv = homology_dir / "human_hits.tsv"
    run_mmseqs_human_filter(candidates_fasta, human_fasta, human_hits_tsv, threads=threads)
    filtered_df = apply_homology_labels(
        tmalign_tsv, human_hits_tsv,
        evalue_max=hcfg["evalue_max"],
        identity_min=hcfg["identity_min_pct"],
    )
    homology_filtered = homology_dir / "homology_filtered.tsv"
    filtered_df.to_csv(homology_filtered, sep="\t", index=False)

    # Step 7: UHGG gut confirmation
    print("\n[Step 7] Running UHGG gut-source confirmation...")
    # source_db column is only joined in at merge_stage2_pool; use ID prefix here
    # (AFDB ids start with "AF-", MGnify ids start with "MGYP").
    mgnify_ids = [tid for tid in filtered_df["target_id"] if not str(tid).startswith("AF-")]
    mgnify_fasta = uhgg_dir / "mgnify_candidates.fasta"
    build_candidate_fasta(mgnify_ids, structures_dir, mgnify_fasta)
    uhgg_hits_tsv = uhgg_dir / "uhgg_hits.tsv"
    if not uhgg_fasta.exists():
        print(f"\n[WARN] UHGG FASTA not found: {uhgg_fasta}")
        print("  Skipping UHGG step — MGnify hits will be marked unresolved.")
        print("  Download in WSL:")
        from scripts.stage2.filter_uhgg import UHGG_FTP
        print(f"    {UHGG_FTP}")
        uhgg_hits_tsv.parent.mkdir(parents=True, exist_ok=True)
        uhgg_hits_tsv.write_text("")
    else:
        run_mmseqs_uhgg(
            candidates_fasta=mgnify_fasta,
            uhgg_fasta=uhgg_fasta,
            out_tsv=uhgg_hits_tsv,
            identity_min=s2["uhgg_identity_min"],
            coverage_min=s2["uhgg_coverage_min"],
            threads=threads,
        )
    uhgg_annotated = uhgg_dir / "uhgg_annotated.tsv"
    annotated_df = apply_gut_confirmed(homology_filtered, uhgg_hits_tsv)
    annotated_df.to_csv(uhgg_annotated, sep="\t", index=False)

    # Step 8: Final merge
    print("\n[Step 8] Merging final Stage 2 pool...")
    merge_stage2_pool(
        uhgg_tsv=uhgg_annotated,
        stage1_pool=stage1_pool,
        out_tsv=Path(s2["stage2_pool"]),
    )
    print(f"\n[DONE] Stage 2 complete: {s2['stage2_pool']}")


def main() -> None:
    p = argparse.ArgumentParser(description="Run the full Stage 2 pipeline.")
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    run_pipeline(Path(args.config), threads=args.threads)


if __name__ == "__main__":
    main()
