"""UHGG gut-source confirmation for MGnify candidates via MMseqs2."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

UHGG_FTP = (
    "wget -c 'http://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes"
    "/human-gut/v2.0/uhgg_catalogue/all_proteins.faa.gz' "
    "-O data/dbs/uhgg_proteins.fasta.gz && "
    "gunzip data/dbs/uhgg_proteins.fasta.gz"
)


def run_mmseqs_uhgg(
    candidates_fasta: Path,
    uhgg_fasta: Path,
    out_tsv: Path,
    identity_min: float,
    coverage_min: float,
    threads: int = 16,
) -> None:
    """Run MMseqs2 easy-search: MGnify candidates vs UHGG protein catalog."""
    check_wsl_tools(["mmseqs"])
    if not uhgg_fasta.exists():
        raise FileNotFoundError(
            f"UHGG protein FASTA not found: {uhgg_fasta}\n"
            f"Download with (in WSL or bash):\n  {UHGG_FTP}"
        )
    tmp_dir = out_tsv.parent / "tmp_mmseqs_uhgg"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "mmseqs", "easy-search",
        to_wsl_path(candidates_fasta),
        to_wsl_path(uhgg_fasta),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--threads", str(threads),
        "--min-seq-id", str(identity_min / 100),
        "-c", str(coverage_min / 100),
        "--cov-mode", "0",
        "--format-output", "query,target,fident,alnlen,qcov,evalue,bits",
    ])


def apply_gut_confirmed(
    input_tsv: Path,
    uhgg_hits_tsv: Path,
) -> pd.DataFrame:
    """Add gut_confirmed column to filtered candidates.

    AFDB entries get gut_confirmed=NA.
    MGnify entries: True if in uhgg_hits_tsv, False otherwise.
    """
    df = pd.read_csv(input_tsv, sep="\t")
    confirmed_ids: set[str] = set()
    if uhgg_hits_tsv.exists() and uhgg_hits_tsv.stat().st_size > 0:
        uhgg_df = pd.read_csv(
            uhgg_hits_tsv, sep="\t",
            header=None,
            names=["query", "target", "fident", "alnlen", "qcov", "evalue", "bits"],
        )
        confirmed_ids = set(uhgg_df["query"].tolist())

    def _gut_confirmed(row):
        # source_db column is only attached at the final merge; derive from id prefix here
        tid = str(row["target_id"])
        if tid.startswith("AF-"):
            return "NA"
        return "True" if tid in confirmed_ids else "False"

    df["gut_confirmed"] = df.apply(_gut_confirmed, axis=1)
    unresolved = (df["gut_confirmed"] == "False").sum()
    print(
        f"UHGG gut confirmation: {len(confirmed_ids)} confirmed, "
        f"{unresolved} mgn_unresolved (kept)"
    )
    return df


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]

    homology_tsv = Path(s2["homology_dir"]) / "homology_filtered.tsv"
    df = pd.read_csv(homology_tsv, sep="\t")
    mgnify_ids = [tid for tid in df["target_id"] if not str(tid).startswith("AF-")]

    from scripts.stage2.filter_human_homology import build_candidate_fasta
    mgnify_fasta = Path(s2["uhgg_dir"]) / "mgnify_candidates.fasta"
    build_candidate_fasta(mgnify_ids, Path(s2["structures_dir"]), mgnify_fasta)

    uhgg_hits_tsv = Path(s2["uhgg_dir"]) / "uhgg_hits.tsv"
    run_mmseqs_uhgg(
        candidates_fasta=mgnify_fasta,
        uhgg_fasta=Path(s2["uhgg_proteins_fasta"]),
        out_tsv=uhgg_hits_tsv,
        identity_min=s2["uhgg_identity_min"],
        coverage_min=s2["uhgg_coverage_min"],
        threads=args.threads,
    )

    result = apply_gut_confirmed(homology_tsv, uhgg_hits_tsv)
    out = Path(s2["uhgg_dir"]) / "uhgg_annotated.tsv"
    result.to_csv(out, sep="\t", index=False)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
