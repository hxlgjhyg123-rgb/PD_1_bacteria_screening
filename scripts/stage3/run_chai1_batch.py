"""Chai-1 batch complex prediction on Modal L40S (chai_lab v0.6.1 API).

For each candidate:
  Chain A: candidate sequence (from PDB ATOM-CA)
  Chain B: PD-1 ECD (Q15116 residues 34-150)
  MSA: results/stage3/msa/<target_id>.a3m for chain A; chain B uses defaults

Outputs:
  results/stage3/chai1_batch/predictions/<target_id>.pdb  (converted from CIF)
  results/stage3/chai1_batch/scores.tsv with ipTM, pTM, chain-pair iPTM
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    # On Modal, script is mounted at /root/; parents[2] doesn't exist.
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    except IndexError:
        pass

# These local imports are only used in the local entrypoint; on Modal worker
# they would fail (scripts.utils not in image). Guard imports.
try:
    from scripts.utils.modal_client import assert_modal_importable, get_modal_token_or_die
    from scripts.utils.pdb_io import extract_chain_residues
    _HAS_LOCAL_UTILS = True
except ImportError:
    _HAS_LOCAL_UTILS = False

import modal

# Q15116 residues 34-150 — PD-1 ECD (IgV-like domain)
# Sequence extracted from data/refs/PD1_ECD.pdb (CA atoms, 117 residues, 34-150)
PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)

APP = modal.App("pdl1-stage3-chai1")
CHAI_IMAGE = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "wget")
    .pip_install("chai_lab==0.6.1", "biopython==1.84", "gemmi", "torch==2.6.0", "pyyaml", "pandas")
)
CHAI_VOL = modal.Volume.from_name("chai-weights", create_if_missing=True)


@APP.function(
    image=CHAI_IMAGE,
    volumes={"/weights": CHAI_VOL},
    gpu="L40S",
    timeout=1800,
    memory=32768,
)
def predict_complex(
    target_id: str, cand_seq: str, msa_pqt_bytes: bytes, msa_pqt_filename: str,
) -> dict:
    """Run Chai-1 for (candidate, PD-1) complex; return ipTM/pTM/PDB.

    Caller pre-converts a3m -> chai_lab's .aligned.pqt format and passes bytes.
    Worker writes pqt to a temp msa_dir + passes to run_inference.
    """
    import os
    import tempfile
    os.environ["CHAI_DOWNLOADS_DIR"] = "/weights"
    from chai_lab.chai1 import run_inference
    import gemmi

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fasta = td / "input.fasta"
        # chai_lab fasta format: >protein|<name>  (entity_type first, then name)
        fasta.write_text(
            f">protein|A\n{cand_seq}\n>protein|B\n{PD1_ECD_SEQ}\n"
        )
        # MSA: chai_lab discovers .aligned.pqt by hash(seq.upper()) basename
        msa_dir = td / "msas"
        msa_dir.mkdir()
        (msa_dir / msa_pqt_filename).write_bytes(msa_pqt_bytes)
        # PD-1 chain B has no MSA in dir -> chai_lab uses single-seq for B


        out_dir = td / "out"
        out_dir.mkdir()
        result = run_inference(
            fasta_file=fasta,
            output_dir=out_dir,
            msa_directory=msa_dir,
            use_esm_embeddings=True,
            use_msa_server=False,        # we provide our own MSA
            num_trunk_recycles=3,
            num_diffn_timesteps=200,
            num_diffn_samples=5,
            num_trunk_samples=1,
            seed=42,
            low_memory=True,
        )

        # Pick best by aggregate_score
        scores = [float(r.aggregate_score) for r in result.ranking_data]
        best_idx = scores.index(max(scores))
        best = result.ranking_data[best_idx]
        best_cif = result.cif_paths[best_idx]

        # Read ipTM, pTM, chain-pair iPTM. PTMScores tensors carry a leading
        # sample dim (squeeze to scalar / 2D).
        iptm = float(best.ptm_scores.interface_ptm.squeeze().item())
        ptm = float(best.ptm_scores.complex_ptm.squeeze().item())
        # per_chain_pair_iptm shape: (..., c, c) -> squeeze sample dim, then [0, 1]
        chain_pair_iptm = best.ptm_scores.per_chain_pair_iptm.squeeze()
        # If still > 2D, take first sample
        while chain_pair_iptm.ndim > 2:
            chain_pair_iptm = chain_pair_iptm[0]
        ab_iptm = float(chain_pair_iptm[0, 1].item())

        # Convert CIF -> PDB
        st = gemmi.read_structure(str(best_cif))
        pdb_bytes = st.make_pdb_string().encode()

        return {
            "target_id": target_id,
            "iptm": iptm,
            "ptm": ptm,
            "ab_iptm": ab_iptm,
            "aggregate_score": float(best.aggregate_score),
            "pdb_bytes": pdb_bytes,
        }


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return "".join(r[1] for r in extract_chain_residues(cands[0], chain="A"))
    raise FileNotFoundError(f"No PDB for {target_id}")


def a3m_to_pqt_bytes(a3m_path: Path) -> tuple[bytes, str]:
    """Convert an .a3m to chai_lab's {hash}.aligned.pqt format. Returns (bytes, filename)."""
    import tempfile
    from chai_lab.data.parsing.msas.aligned_pqt import merge_a3m_in_directory
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # Place .a3m in a temp dir; chai_lab reads everything matching *.a3m
        # Stem must be a recognized source name OR will default to UNIREF90.
        # Our a3m is concat of uniref + bfd; treat as UNIREF90 for simplicity.
        target_a3m = td / "uniref.a3m"
        target_a3m.write_bytes(a3m_path.read_bytes())
        out_dir = td / "out"
        out_dir.mkdir()
        merge_a3m_in_directory(td, output_directory=out_dir)
        pqt_files = list(out_dir.glob("*.aligned.pqt"))
        if not pqt_files:
            raise RuntimeError(f"merge_a3m_in_directory produced no pqt for {a3m_path}")
        return pqt_files[0].read_bytes(), pqt_files[0].name


@APP.local_entrypoint()
def main(
    config: str = "config.yaml",
    limit: int = 0,
    target_ids: str = "",
    pool_path: str = "",
    allow_no_msa: bool = False,
):
    cfg = yaml.safe_load(Path(config).read_text())
    s2 = cfg["stage2"]
    s3 = cfg["stage3"]
    actual_pool = pool_path or s3["input_pool"]
    print(f"  Pool: {actual_pool}  allow_no_msa={allow_no_msa}")
    pool = pd.read_csv(actual_pool, sep="\t")
    if target_ids:
        wanted = set(target_ids.split(","))
        pool = pool[pool["target_id"].isin(wanted)]
        print(f"  Filtered to {len(pool)} target(s) by --target-ids")
    elif limit > 0:
        pool = pool.head(limit)
    chai_dir = Path(s3["chai1_dir"])
    pred_dir = chai_dir / "predictions"
    pred_dir.mkdir(parents=True, exist_ok=True)
    msa_dir = Path(s3["msa_dir"])
    structures_dir = Path(s2["structures_dir"])

    jobs = []
    no_msa_count = 0
    for tid in pool["target_id"]:
        out_pdb = pred_dir / f"{tid}.pdb"
        if out_pdb.exists():
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        msa = msa_dir / f"{tid}.a3m"
        if msa.exists():
            try:
                pqt_bytes, pqt_filename = a3m_to_pqt_bytes(msa)
            except Exception as e:
                print(f"  [SKIP] {tid}: a3m->pqt failed: {e}")
                continue
        elif allow_no_msa:
            # No MSA -> empty pqt + non-matching filename; chai_lab falls back to single-seq.
            # Positive control PDL1+PD-1 with empty pqt yielded ipTM=0.86, so this is acceptable.
            pqt_bytes = b""
            pqt_filename = "no_msa.aligned.pqt"
            no_msa_count += 1
        else:
            print(f"  [SKIP] {tid}: no MSA at {msa}")
            continue
        jobs.append((tid, seq, pqt_bytes, pqt_filename))
    if no_msa_count:
        print(f"  {no_msa_count}/{len(jobs)} jobs run with NO MSA (single-seq fallback)")

    print(f"  Dispatching {len(jobs)} Chai-1 jobs on Modal L40S...")
    rows = []
    for (tid, _, _, _), result in zip(
        jobs,
        predict_complex.map(
            [j[0] for j in jobs], [j[1] for j in jobs],
            [j[2] for j in jobs], [j[3] for j in jobs],
        ),
    ):
        (pred_dir / f"{tid}.pdb").write_bytes(result["pdb_bytes"])
        rows.append({k: v for k, v in result.items() if k != "pdb_bytes"})
        print(f"  [OK] {tid}: iptm={result['iptm']:.3f} ptm={result['ptm']:.3f} ab_iptm={result['ab_iptm']:.3f}")

    out_tsv = chai_dir / "scores.tsv"
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Chai-1 scores: {out_tsv}")


if __name__ == "__main__":
    if _HAS_LOCAL_UTILS:
        assert_modal_importable()
        get_modal_token_or_die()
    print("Use `modal run scripts/stage3/run_chai1_batch.py` to dispatch.")
