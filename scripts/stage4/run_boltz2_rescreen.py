"""Tier 1B: Boltz-2 batch rescreen on Modal A10G with 12 recycles + MSA server."""
from __future__ import annotations
import json
from pathlib import Path
import modal
import yaml
# NOTE: pandas imported lazily inside main() because Modal container lacks it

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)
APP = modal.App("pdl1-stage4-boltz-rescreen")
app = APP  # `modal deploy` CLI looks for lowercase `app`
IMAGE = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "wget")
    .pip_install("boltz==2.1.1", "biopython==1.84", "gemmi", "pyyaml", "pandas")
)
WTVOL = modal.Volume.from_name("boltz-weights", create_if_missing=True)
OUTVOL = modal.Volume.from_name("pdl1-stage4-boltz", create_if_missing=True)


@APP.function(image=IMAGE, gpu="A10G", timeout=1800, memory=32768,
              volumes={"/weights": WTVOL, "/out": OUTVOL}, retries=1)
def predict_boltz(target_id: str, query_seq: str) -> dict:
    import os, subprocess, tempfile, glob, traceback
    import gemmi
    os.environ["BOLTZ_CACHE"] = "/weights"
    outv = Path("/out")
    out_pdb = outv / f"{target_id}_rank_001.pdb"
    out_json = outv / f"{target_id}_scores.json"
    if out_pdb.exists() and out_json.exists():
        return {"target_id": target_id, "status": "cached"}
    try:
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            yaml_path = td / f"{target_id}.yaml"
            yaml.safe_dump({
                "version": 1,
                "sequences": [
                    {"protein": {"id": "A", "sequence": PD1_ECD_SEQ}},
                    {"protein": {"id": "B", "sequence": query_seq}},
                ],
            }, yaml_path.open("w"), sort_keys=False)
            out = td / "out"
            out.mkdir()
            r = subprocess.run(
                ["boltz", "predict", str(yaml_path),
                 "--use_msa_server",
                 "--out_dir", str(out),
                 "--diffusion_samples", "1",
                 "--recycling_steps", "12",
                 "--output_format", "pdb",
                 "--cache", "/weights"],
                capture_output=True, text=True, timeout=1500,
            )
            if r.returncode != 0:
                raise RuntimeError(f"boltz rc={r.returncode}\nSTDERR:\n{r.stderr[-2000:]}")
            confs = sorted((out).rglob(f"confidence_{target_id}_model_*.json"))
            if not confs:
                confs = sorted(out.rglob("confidence_*_model_*.json"))
            best = max(confs, key=lambda p: json.load(open(p)).get("confidence_score", 0))
            c = json.loads(best.read_text())
            stem = best.name.replace("confidence_", "").replace(".json", "")
            pdbs = list(best.parent.glob(f"{stem}.pdb"))
            if not pdbs:
                cifs = list(best.parent.glob(f"{stem}.cif"))
                st = gemmi.read_structure(str(cifs[0]))
                out_pdb.write_bytes(st.make_pdb_string().encode())
            else:
                out_pdb.write_bytes(pdbs[0].read_bytes())
            ab = c.get("pair_chains_iptm", {}).get("0", {}).get("1", c.get("iptm", 0))
            out_json.write_text(json.dumps({
                "target_id": target_id,
                "iptm": float(c["iptm"]),
                "ptm": float(c["ptm"]),
                "ab_iptm": float(ab),
                "complex_plddt": float(c.get("complex_plddt", 0)),
            }))
            OUTVOL.commit()
            return {"target_id": target_id, "status": "ok",
                    "iptm": float(c["iptm"])}
    except Exception:
        (outv / f"{target_id}_error.txt").write_text(traceback.format_exc())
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
    print(f"dispatching {len(inputs)} Boltz-2 jobs (12 recycles, 1 sample)")
    ok = err = cached = 0
    for r in predict_boltz.map([i[0] for i in inputs], [i[1] for i in inputs]):
        if r["status"] == "ok": ok += 1
        elif r["status"] == "cached": cached += 1
        else: err += 1
    print(f"[DONE] ok={ok} cached={cached} err={err}")
