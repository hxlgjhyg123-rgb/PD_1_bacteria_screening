"""Ad-hoc ColabFold (AlphaFold2-Multimer) complex prediction on Modal L40S.

Independent-architecture cross-check vs the AF3-family tools (Chai-1 / Boltz-2 / AF3).
Same complex: chain A = query peptide, chain B = human PD-1 ECD.

Robust to flaky CN->Modal network: the worker persists results to a Modal Volume
and commits; the local side spawns with --detach (short connection) and polls the
volume separately. Survives the local connection dropping mid-job.

Dispatch (detached):
  modal run --detach scripts/stage3/run_colabfold_adhoc.py
Then poll the volume:
  modal volume get pdl1-adhoc-out colabfold_result.json <local_path>
"""
from __future__ import annotations
from pathlib import Path

import modal

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)

TID = "A0A316RCM8_564_650"
SEQ = ("NPAKKIVAAKKKINTKKGKTVKIVIKVAAKNPKKVTTDAVKVSGKKIKVKKITKKAGKITI"
       "KVKALKKGKRIVKIKVGKASTKVTLNVR")

APP = modal.App("pdl1-stage3-colabfold")

CF_IMAGE = (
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

# Results land here so retrieval is decoupled from the (flaky) job connection.
OUTVOL = modal.Volume.from_name("pdl1-adhoc-out", create_if_missing=True)


# A10G (Ampere sm_86): localcolabfold's jaxlib has native cubins for Ampere,
# but apparently not for L40S/Ada (sm_89) -> PTX fallback made AF2's huge graph
# pathologically slow to compile (small matmul was fine; AF2 timed out >50min).
@APP.function(image=CF_IMAGE, gpu="A10G", timeout=2400, memory=32768,
              volumes={"/out": OUTVOL})
def predict_colabfold(target_id: str, seq_a: str, seq_b: str) -> dict:
    import os
    import json
    import subprocess
    import tempfile
    import statistics
    import traceback

    os.environ["PATH"] = CF_BIN + ":" + os.environ.get("PATH", "")
    outv = Path("/out")

    # Clear stale markers from prior runs.
    for f in ("colabfold_result.json", "colabfold_error.txt"):
        p = outv / f
        if p.exists():
            p.unlink()
    OUTVOL.commit()

    try:
        # --- GPU diagnostic written to volume so it can be read within ~2 min ---
        gl = []
        smi = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True)
        gl.append("nvidia-smi: " + (smi.stdout.strip() or smi.stderr.strip()[:200]))
        bench = subprocess.run(
            [f"{CF_BIN}/python", "-c",
             "import time, jax, jax.numpy as jnp;"
             "print('DEV', jax.devices());"
             "x=jnp.ones((4096,4096));"
             "t=time.time();"
             "[(x@x).block_until_ready() for _ in range(5)];"
             "print('MATMUL_5x4096_sec', round(time.time()-t,3))"],
            capture_output=True, text=True,
        )
        gl.append("bench_out: " + bench.stdout.strip())
        gl.append("bench_err: " + bench.stderr.strip()[-400:])
        (outv / "gpu_check.txt").write_text("\n".join(gl))
        OUTVOL.commit()
        print("\n".join(gl), flush=True)

        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            fasta = td / "in.fasta"
            fasta.write_text(f">{target_id}\n{seq_a}:{seq_b}\n")  # ':' = chain break
            out = td / "out"
            out.mkdir()
            r = subprocess.run(
                [
                    f"{CF_BIN}/colabfold_batch",
                    "--num-recycle", "1",
                    "--num-models", "1",
                    "--model-type", "alphafold2_multimer_v3",
                    "--msa-mode", "single_sequence",  # no MSA: avoids the
                    # mmseqs2 hang on this low-complexity seq; matches Chai-1
                    str(fasta), str(out),
                ],
                capture_output=True, text=True, timeout=1800,
            )
            # persist colabfold's own log regardless of outcome
            (outv / "cf_log.txt").write_text(
                f"rc={r.returncode}\nSTDOUT:\n{r.stdout[-4000:]}\nSTDERR:\n{r.stderr[-4000:]}")
            OUTVOL.commit()
            if r.returncode != 0:
                raise RuntimeError(
                    f"colabfold_batch failed ({r.returncode}):\n"
                    f"STDOUT:\n{r.stdout[-3000:]}\nSTDERR:\n{r.stderr[-3000:]}"
                )

            score_files = sorted(out.glob("*_scores_rank_001_*.json"))
            if not score_files:
                score_files = sorted(out.glob("*_scores_rank_001*.json"))
            if not score_files:
                raise FileNotFoundError(
                    "no rank_001 scores json. outputs:\n"
                    + "\n".join(p.name for p in out.iterdir())
                )
            c = json.loads(score_files[0].read_text())
            plddt = c.get("plddt", [])
            mean_plddt = (float(statistics.mean(plddt))
                          if isinstance(plddt, list) and plddt else 0.0)
            res = {
                "target_id": target_id,
                "iptm": float(c.get("iptm", 0.0)),
                "ptm": float(c.get("ptm", 0.0)),
                "mean_plddt": mean_plddt,
                "scores_filename": score_files[0].name,
            }
            (outv / "colabfold_result.json").write_text(json.dumps(res, indent=2))
            pdb_files = sorted(out.glob("*_unrelaxed_rank_001_*.pdb"))
            if pdb_files:
                (outv / f"{target_id}_colabfold.pdb").write_bytes(pdb_files[0].read_bytes())
            OUTVOL.commit()
            print(f"[OK] iptm={res['iptm']:.3f} ptm={res['ptm']:.3f}", flush=True)
            return res
    except Exception:
        (outv / "colabfold_error.txt").write_text(traceback.format_exc())
        OUTVOL.commit()
        raise


@APP.local_entrypoint()
def main():
    # Spawn and return immediately; --detach keeps it alive server-side.
    call = predict_colabfold.spawn(TID, SEQ, PD1_ECD_SEQ)
    print(f"SPAWNED call_id={call.object_id}")
    print("Poll: modal volume get pdl1-adhoc-out colabfold_result.json <dest>")
