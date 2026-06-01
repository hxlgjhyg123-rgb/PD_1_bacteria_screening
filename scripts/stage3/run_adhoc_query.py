"""Ad-hoc single-sequence complex prediction: one query peptide vs human PD-1.

Reuses the exact Stage 3 Modal functions so the ipTM is directly comparable to
cross_validation.tsv:
  * Chai-1  : no-MSA single-seq fallback (same as the 504-candidate batch)
  * Boltz-2 : --use_msa_server (ColabFold), same as the cross-val batch

Run from project root:
  PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage3/run_adhoc_query.py
"""
from __future__ import annotations
import json
from pathlib import Path

from scripts.stage3.run_chai1_batch import APP as CHAI_APP, predict_complex
from scripts.stage3.run_boltz2_batch import APP as BOLTZ_APP, predict_boltz

# A0A316RCM8 residues 564-650 (UniProt entry now DELETED; seq from UniParc UPI000D7B183B)
TID = "A0A316RCM8_564_650"
SEQ = ("NPAKKIVAAKKKINTKKGKTVKIVIKVAAKNPKKVTTDAVKVSGKKIKVKKITKKAGKITI"
       "KVKALKKGKRIVKIKVGKASTKVTLNVR")

OUT = Path("results/stage3/adhoc")
OUT.mkdir(parents=True, exist_ok=True)


def _save_pdb(result: dict, tag: str) -> dict:
    pdb = result.pop("pdb_bytes", None)
    if pdb:
        (OUT / f"{TID}_{tag}.pdb").write_bytes(pdb)
    return result


def main():
    print(f"Query {TID}  len={len(SEQ)}", flush=True)
    results = {"target_id": TID, "sequence": SEQ, "len": len(SEQ)}

    print("[Chai-1] dispatching (no-MSA single-seq, matches 504 batch)...", flush=True)
    with CHAI_APP.run():
        chai = predict_complex.remote(TID, SEQ, b"", "no_msa.aligned.pqt")
    chai = _save_pdb(chai, "chai1")
    results["chai"] = chai
    print(f"[Chai-1] iptm={chai['iptm']:.3f} ptm={chai['ptm']:.3f} "
          f"ab_iptm={chai['ab_iptm']:.3f}", flush=True)

    print("[Boltz-2] dispatching (--use_msa_server)...", flush=True)
    with BOLTZ_APP.run():
        boltz = predict_boltz.remote(TID, SEQ)
    boltz = _save_pdb(boltz, "boltz2")
    results["boltz"] = boltz
    print(f"[Boltz-2] iptm={boltz['iptm']:.3f} ptm={boltz['ptm']:.3f} "
          f"ab_iptm={boltz['ab_iptm']:.3f} conf={boltz['confidence_score']:.3f}",
          flush=True)

    (OUT / "adhoc_result.json").write_text(json.dumps(results, indent=2, default=float))
    print(f"\n[DONE] -> {OUT/'adhoc_result.json'}", flush=True)
    print(f"  Chai-1  ipTM = {chai['iptm']:.3f}")
    print(f"  Boltz-2 ipTM = {boltz['iptm']:.3f}")


if __name__ == "__main__":
    main()
