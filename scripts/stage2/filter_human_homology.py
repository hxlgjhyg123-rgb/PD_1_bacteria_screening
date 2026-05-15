"""Filter candidates by human sequence homology using MMseqs2."""
from __future__ import annotations
import argparse
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}

HUMAN_PROTEOME_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?format=fasta&query=reviewed%3Atrue+AND+organism_id%3A9606"
)


def extract_seqres_from_pdb(lines: list[str]) -> str:
    """Parse SEQRES records from PDB lines; return one-letter sequence."""
    residues: list[str] = []
    for line in lines:
        if not line.startswith("SEQRES"):
            continue
        tokens = line.split()[4:]
        for tok in tokens:
            residues.append(_AA3_TO_1.get(tok.upper(), "X"))
    return "".join(residues)


def extract_sequence_from_atom(lines: list[str]) -> str:
    """Reconstruct sequence from CA ATOM records.

    Used as fallback for PDBs lacking SEQRES (e.g. ESM-Atlas MGnify predictions).
    Takes one residue per CA atom in order.
    """
    residues: list[str] = []
    seen_keys: set[tuple] = set()
    for line in lines:
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        if len(line) < 27:
            continue
        atom_name = line[12:16].strip()
        if atom_name != "CA":
            continue
        resname = line[17:20].strip().upper()
        chain = line[21]
        resseq = line[22:27].strip()
        key = (chain, resseq)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        residues.append(_AA3_TO_1.get(resname, "X"))
    return "".join(residues)


def extract_protein_sequence(lines: list[str]) -> str:
    """SEQRES first; fall back to ATOM-CA when SEQRES is absent."""
    seq = extract_seqres_from_pdb(lines)
    if seq:
        return seq
    return extract_sequence_from_atom(lines)


def label_homology(
    evalue: float,
    identity: float,
    evalue_max: float,
    identity_min: float,
) -> str:
    """Classify a MMseqs2 hit as hard_excluded / soft_hgt / none.

    hard_excluded: evalue < evalue_max AND identity >= identity_min
    soft_hgt:      evalue < evalue_max AND identity < identity_min (possible HGT)
    none:          not significant
    """
    if evalue >= evalue_max:
        return "none"
    if identity >= identity_min:
        return "hard_excluded"
    return "soft_hgt"


def parse_mmseqs_hits(
    hits_tsv: Path,
    evalue_threshold: float = 1e-3,
) -> dict[str, dict]:
    """Parse MMseqs2 easy-search output (no header). Return best hit per query.

    Columns expected: query target identity alnlen mismatch gapopen qstart qend
                      tstart tend evalue bitscore
    Only returns entries where evalue <= evalue_threshold.
    """
    cols = [
        "query", "target", "identity", "alnlen",
        "mismatch", "gapopen", "qstart", "qend",
        "tstart", "tend", "evalue", "bitscore",
    ]
    df = pd.read_csv(hits_tsv, sep="\t", header=None, names=cols)
    df["evalue"] = df["evalue"].astype(float)
    df["identity"] = df["identity"].astype(float)
    significant = df[df["evalue"] <= evalue_threshold]
    # keep best (lowest evalue) hit per query
    best = significant.sort_values("evalue").drop_duplicates(subset="query", keep="first")
    result: dict[str, dict] = {}
    for _, row in best.iterrows():
        result[row["query"]] = {
            "target": row["target"],
            "evalue": float(row["evalue"]),
            "identity": float(row["identity"]),
            "alnlen": int(row["alnlen"]),
        }
    return result


def build_candidate_fasta(
    target_ids: list[str],
    structures_dir: Path,
    out_fasta: Path,
) -> None:
    """Write a FASTA with sequences extracted from downloaded PDB SEQRES records."""
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with out_fasta.open("w") as fh:
        for tid in target_ids:
            base = tid.split(".")[0]
            for subdir in ["afdb", "mgnify"]:
                candidates = list((structures_dir / subdir).glob(f"{base}*.pdb"))
                if candidates:
                    pdb_lines = candidates[0].read_text(errors="replace").splitlines()
                    seq = extract_protein_sequence(pdb_lines)
                    if seq:
                        fh.write(f">{tid}\n{seq}\n")
                        written += 1
                    break
    print(f"  FASTA written: {written} sequences -> {out_fasta}")


def download_human_proteome(out_fasta: Path, retries: int = 3) -> None:
    """Download UniProt human reviewed proteome FASTA."""
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    import time
    for attempt in range(1, retries + 1):
        try:
            print(f"  Downloading human proteome (attempt {attempt})...")
            urllib.request.urlretrieve(HUMAN_PROTEOME_URL, out_fasta)
            print(f"  Done: {out_fasta}")
            return
        except Exception as e:
            if attempt == retries:
                raise
            wait = 2 ** attempt
            print(f"  Error: {e}; retrying in {wait}s")
            time.sleep(wait)


def run_mmseqs_human_filter(
    candidates_fasta: Path,
    human_fasta: Path,
    out_tsv: Path,
    threads: int = 16,
    sensitivity: float = 7.5,
) -> None:
    """Run MMseqs2 easy-search: candidates vs human proteome."""
    check_wsl_tools(["mmseqs"])
    tmp_dir = out_tsv.parent / "tmp_mmseqs"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "mmseqs", "easy-search",
        to_wsl_path(candidates_fasta),
        to_wsl_path(human_fasta),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--threads", str(threads),
        "-s", str(sensitivity),
        "--format-output",
        "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits",
    ])


def apply_homology_labels(
    tmalign_tsv: Path,
    hits_tsv: Path | None,
    evalue_max: float,
    identity_min: float,
) -> pd.DataFrame:
    """Join TM-align survivors with MMseqs2 hits; add human_homology label.

    Returns DataFrame with hard_excluded rows removed.
    """
    df = pd.read_csv(tmalign_tsv, sep="\t")
    if hits_tsv is None or not Path(hits_tsv).exists():
        df["human_homology"] = "none"
        return df

    hits = parse_mmseqs_hits(hits_tsv)
    labels: list[str] = []
    for tid in df["target_id"]:
        hit = hits.get(tid)
        if hit is None:
            labels.append("none")
        else:
            labels.append(
                label_homology(
                    hit["evalue"], hit["identity"], evalue_max, identity_min
                )
            )
    df["human_homology"] = labels
    filtered = df[df["human_homology"] != "hard_excluded"].copy()
    n_removed = len(df) - len(filtered)
    print(
        f"  Human homology: {n_removed} hard_excluded removed; "
        f"{filtered['human_homology'].eq('soft_hgt').sum()} soft_hgt retained"
    )
    return filtered


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]

    structures_dir = Path(s2["structures_dir"])
    homology_dir = Path(s2["homology_dir"])
    tmalign_tsv = Path(s2["tmalign_dir"]) / "tmalign_scores.tsv"
    human_fasta = Path(s2["human_proteome_fasta"])
    candidates_fasta = homology_dir / "candidates.fasta"
    hits_tsv = homology_dir / "human_hits.tsv"
    out_tsv = homology_dir / "homology_filtered.tsv"

    df_tm = pd.read_csv(tmalign_tsv, sep="\t")
    target_ids = df_tm["target_id"].tolist()

    build_candidate_fasta(target_ids, structures_dir, candidates_fasta)

    if not human_fasta.exists():
        download_human_proteome(human_fasta)

    run_mmseqs_human_filter(candidates_fasta, human_fasta, hits_tsv, args.threads)

    result = apply_homology_labels(
        tmalign_tsv, hits_tsv,
        evalue_max=float(cfg.get("human_homology", {}).get("evalue_max", 1e-10)),
        identity_min=float(cfg.get("human_homology", {}).get("identity_min", 30.0)),
    )
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out_tsv, sep="\t", index=False)
    print(f"  Homology-filtered pool: {len(result)} -> {out_tsv}")


if __name__ == "__main__":
    main()
