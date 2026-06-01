# scripts/stage4/run_colabfold_rescreen.py
"""Tier 1A: AF2-Multimer ColabFold batch rescreen on Modal A10G.

Settings: alphafold2_multimer_v3, MSA mmseqs2_uniref_env, 12 recycles, 1 model,
1 seed. (Spec called for 5 models × 12 recycles but smoke test showed that
exceeds 35 min/candidate → infeasible for 2013-candidate batch. Reduced to
1 model since Boltz provides cross-architecture ensemble check at Tier 2.
The 1-model deep-recycle setting reproduces the A0A7W6HUA9 0.85 ipTM audit.)
"""
from __future__ import annotations
import json
import sys
from pathlib import Path
import modal

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)
APP = modal.App("pdl1-stage4-af2-rescreen")
IMAGE = (
    modal.Image.debian_slim(python_version="3.10")
    .apt_install("git", "wget", "curl", "aria2", "gawk", "tar", "bzip2",
                 "libgomp1", "libstdc++6")
    .run_commands(
        "mkdir -p /opt/cf && cd /opt/cf && "
        "wget -q https://raw.githubusercontent.com/YoshitakaMo/localcolabfold/main/install_colabbatch_linux.sh && "
        "bash install_colabbatch_linux.sh",
    )
)
CF_BIN = "/opt/cf/localcolabfold/colabfold-conda/bin"
OUTVOL = modal.Volume.from_name("pdl1-stage4-af2", create_if_missing=True)


@APP.function(image=IMAGE, gpu="A10G", timeout=2400, memory=32768,
              volumes={"/out": OUTVOL}, retries=1)
def predict_af2(target_id: str, query_seq: str) -> dict:
    import os, subprocess, tempfile, glob, statistics, traceback
    os.environ["PATH"] = CF_BIN + ":" + os.environ.get("PATH", "")
    outv = Path("/out")
    out_pdb = outv / f"{target_id}_rank_001.pdb"
    out_json = outv / f"{target_id}_scores.json"
    if out_pdb.exists() and out_json.exists():
        return {"target_id": target_id, "status": "cached"}
    try:
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            fasta = td / "in.fasta"
            fasta.write_text(f">{target_id}\n{PD1_ECD_SEQ}:{query_seq}\n")
            out = td / "out"
            out.mkdir()
            r = subprocess.run(
                [f"{CF_BIN}/colabfold_batch",
                 "--num-recycle", "12",
                 "--num-models", "1",
                 "--model-type", "alphafold2_multimer_v3",
                 "--msa-mode", "mmseqs2_uniref_env",
                 str(fasta), str(out)],
                capture_output=True, text=True, timeout=1500,
            )
            if r.returncode != 0:
                raise RuntimeError(f"colabfold rc={r.returncode}\n"
                                   f"STDERR:\n{r.stderr[-2000:]}")
            score_files = sorted(out.glob("*_scores_rank_001_*.json"))
            pdb_files = sorted(out.glob("*_unrelaxed_rank_001_*.pdb"))
            if not score_files or not pdb_files:
                raise FileNotFoundError("no rank_001 outputs")
            all_scores = []
            for sf in sorted(out.glob("*_scores_rank_*.json")):
                d = json.loads(sf.read_text())
                all_scores.append({"iptm": d.get("iptm"),
                                   "ptm": d.get("ptm")})
            top = json.loads(score_files[0].read_text())
            mean_plddt = (float(statistics.mean(top.get("plddt", [])))
                          if top.get("plddt") else 0.0)
            out_pdb.write_bytes(pdb_files[0].read_bytes())
            out_json.write_text(json.dumps({
                "target_id": target_id,
                "iptm": float(top.get("iptm", 0)),
                "ptm": float(top.get("ptm", 0)),
                "mean_plddt": mean_plddt,
                "all_models": all_scores,
            }))
            OUTVOL.commit()
            return {"target_id": target_id, "status": "ok",
                    "iptm": float(top.get("iptm", 0))}
    except Exception:
        err = outv / f"{target_id}_error.txt"
        err.write_text(traceback.format_exc())
        OUTVOL.commit()
        return {"target_id": target_id, "status": "error"}


@APP.local_entrypoint()
def main(manifest: str = "results/stage4/rescreen_manifest.tsv",
        limit: int = 0):
    import pandas as pd
    df = pd.read_csv(manifest, sep="\t")
    df = df[df["sequence"].notna() & (df["sequence"] != "")]
    if limit > 0:
        df = df.head(limit)
    inputs = list(zip(df["target_id"].tolist(), df["sequence"].tolist()))
    print(f"dispatching {len(inputs)} AF2 jobs (12 recycles, 5 models)")
    ok = err = cached = 0
    for r in predict_af2.map([i[0] for i in inputs], [i[1] for i in inputs]):
        if r["status"] == "ok": ok += 1
        elif r["status"] == "cached": cached += 1
        else: err += 1
    print(f"[DONE] ok={ok} cached={cached} err={err}")
