"""Boltz-2 batch complex prediction on Modal L40S (cross-validation of Chai-1 top10).

Same A=candidate, B=PD-1 ECD setup as Chai-1. MSA via --use_msa_server
(ColabFold inside container). Output ipTM/pTM compared against Chai-1.

Usage:
  modal run scripts/stage3/run_boltz2_batch.py \
      --top-tsv results/stage3/chai1_batch/top10.tsv
"""
from __future__ import annotations
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    except IndexError:
        pass

try:
    from scripts.utils.modal_client import assert_modal_importable, get_modal_token_or_die
    from scripts.utils.pdb_io import extract_chain_residues
    _HAS_LOCAL_UTILS = True
except ImportError:
    _HAS_LOCAL_UTILS = False

import modal

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)

APP = modal.App("pdl1-stage3-boltz2")
BOLTZ_IMAGE = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "wget")
    .pip_install("boltz==2.1.1", "biopython==1.84", "gemmi", "pyyaml", "pandas")
)
BOLTZ_VOL = modal.Volume.from_name("boltz-weights", create_if_missing=True)


@APP.function(
    image=BOLTZ_IMAGE,
    volumes={"/weights": BOLTZ_VOL},
    gpu="L40S",
    timeout=1800,
    memory=32768,
)
def predict_boltz(target_id: str, cand_seq: str) -> dict:
    """Run Boltz-2 for (candidate, PD-1) complex; return iPTM/pTM/PDB."""
    import os
    import subprocess
    import tempfile
    import glob
    import json

    os.environ["BOLTZ_CACHE"] = "/weights"
    import gemmi

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        yaml_path = td / f"{target_id}.yaml"
        yaml_data = {
            "version": 1,
            "sequences": [
                {"protein": {"id": "A", "sequence": cand_seq}},
                {"protein": {"id": "B", "sequence": PD1_ECD_SEQ}},
            ],
        }
        yaml_path.write_text(yaml.safe_dump(yaml_data, sort_keys=False))

        out_dir = td / "out"
        out_dir.mkdir()
        # Use MSA server (ColabFold) for both chains.
        # diffusion_samples=5 to match Chai-1 sampling.
        result = subprocess.run(
            [
                "boltz", "predict", str(yaml_path),
                "--use_msa_server",
                "--out_dir", str(out_dir),
                "--diffusion_samples", "5",
                "--recycling_steps", "3",
                "--output_format", "pdb",
                "--cache", "/weights",
            ],
            capture_output=True, text=True, timeout=1500,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"boltz predict failed ({result.returncode}):\n"
                f"STDOUT:\n{result.stdout[-2000:]}\nSTDERR:\n{result.stderr[-2000:]}"
            )

        # Discover prediction artifacts
        pred_root = out_dir / f"boltz_results_{target_id}" / "predictions" / target_id
        conf_paths = sorted(pred_root.glob(f"confidence_{target_id}_model_*.json"))
        if not conf_paths:
            # boltz sometimes places under a different stem
            conf_paths = sorted((out_dir).rglob("confidence_*_model_*.json"))
        if not conf_paths:
            raise FileNotFoundError(
                f"No confidence JSON found. Outputs:\n"
                + "\n".join(str(p) for p in out_dir.rglob("*"))[:3000]
            )

        # Pick best by confidence_score
        scored = []
        for cp in conf_paths:
            with open(cp) as f:
                c = json.load(f)
            scored.append((float(c.get("confidence_score", 0.0)), cp, c))
        scored.sort(reverse=True)
        best_score, best_cp, best_conf = scored[0]

        # Locate matching PDB
        stem = best_cp.name.replace("confidence_", "").replace(".json", "")
        pdb_candidates = list(best_cp.parent.glob(f"{stem}.pdb"))
        if not pdb_candidates:
            cif_candidates = list(best_cp.parent.glob(f"{stem}.cif"))
            if not cif_candidates:
                raise FileNotFoundError(f"No PDB/CIF for {stem}")
            st = gemmi.read_structure(str(cif_candidates[0]))
            pdb_bytes = st.make_pdb_string().encode()
        else:
            pdb_bytes = pdb_candidates[0].read_bytes()

        # pair_chains_iptm: {"0": {"0": x, "1": y}, "1": {...}}
        pci = best_conf.get("pair_chains_iptm", {})
        ab_iptm = float(pci.get("0", {}).get("1", best_conf["iptm"]))

        return {
            "target_id": target_id,
            "iptm": float(best_conf["iptm"]),
            "ptm": float(best_conf["ptm"]),
            "ab_iptm": ab_iptm,
            "confidence_score": float(best_conf["confidence_score"]),
            "complex_plddt": float(best_conf.get("complex_plddt", 0.0)),
            "pdb_bytes": pdb_bytes,
        }


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return "".join(r[1] for r in extract_chain_residues(cands[0], chain="A"))
    raise FileNotFoundError(f"No PDB for {target_id}")


@APP.local_entrypoint()
def main(
    config: str = "config.yaml",
    top_tsv: str = "results/stage3/chai1_batch/top10.tsv",
):
    cfg = yaml.safe_load(Path(config).read_text())
    s2 = cfg["stage2"]
    structures_dir = Path(s2["structures_dir"])
    out_dir = Path("results/stage3/boltz2_batch")
    pred_dir = out_dir / "predictions"
    pred_dir.mkdir(parents=True, exist_ok=True)

    top = pd.read_csv(top_tsv, sep="\t")
    print(f"  Boltz-2 cross-val on {len(top)} candidates from {top_tsv}")

    jobs = []
    for tid in top["target_id"]:
        out_pdb = pred_dir / f"{tid}.pdb"
        if out_pdb.exists():
            print(f"  [SKIP] {tid} (exists)")
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        jobs.append((tid, seq))

    print(f"  Dispatching {len(jobs)} Boltz-2 jobs on Modal L40S...")
    rows = []
    for (tid, _), result in zip(
        jobs,
        predict_boltz.map([j[0] for j in jobs], [j[1] for j in jobs]),
    ):
        (pred_dir / f"{tid}.pdb").write_bytes(result["pdb_bytes"])
        rows.append({k: v for k, v in result.items() if k != "pdb_bytes"})
        print(
            f"  [OK] {tid}: iptm={result['iptm']:.3f} ptm={result['ptm']:.3f} "
            f"ab_iptm={result['ab_iptm']:.3f} conf={result['confidence_score']:.3f}"
        )

    out_tsv = out_dir / "scores.tsv"
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Boltz-2 scores: {out_tsv}")


if __name__ == "__main__":
    if _HAS_LOCAL_UTILS:
        assert_modal_importable()
        get_modal_token_or_die()
    print("Use `modal run scripts/stage3/run_boltz2_batch.py` to dispatch.")
