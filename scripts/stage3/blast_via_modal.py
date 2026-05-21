"""Run EBI BLAST from a Modal worker (stable US/EU connectivity).

Bypasses China→EBI network reliability issues by submitting via Modal container.
Each candidate runs in its own Modal call (cheap, no GPU needed).

Usage:
  modal run scripts/stage3/blast_via_modal.py --top-n 7 --email <email>
"""
from __future__ import annotations
import sys
from pathlib import Path

import modal

APP = modal.App("pdl1-stage3-blast")
IMAGE = modal.Image.debian_slim(python_version="3.12").pip_install(
    "requests==2.32.3", "biopython==1.84", "pandas"
)

EBI_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


@APP.function(image=IMAGE, timeout=1800, retries=2)
def blast_ebi(target_id: str, sequence: str, email: str,
              database: str = "uniref90") -> dict:
    """Submit + poll + fetch from EBI BLAST inside Modal container."""
    import time
    import requests

    # Submit
    r = requests.post(
        f"{EBI_BASE}/run",
        data={
            "email": email, "program": "blastp", "stype": "protein",
            "database": database, "sequence": sequence,
            "matrix": "BLOSUM62", "alignments": "20", "scores": "20",
            "exp": "1e-3",
        },
        timeout=60,
    )
    r.raise_for_status()
    job_id = r.text.strip()

    # Poll
    deadline = time.time() + 1500
    while time.time() < deadline:
        rs = requests.get(f"{EBI_BASE}/status/{job_id}", timeout=60)
        s = rs.text.strip()
        if s in ("FINISHED", "FAILURE", "ERROR", "NOT_FOUND"):
            break
        time.sleep(15)
    else:
        return {"target_id": target_id, "status": "TIMEOUT", "job_id": job_id}

    if s != "FINISHED":
        return {"target_id": target_id, "status": f"FAIL_{s}", "job_id": job_id}

    # Fetch XML
    rx = requests.get(f"{EBI_BASE}/result/{job_id}/xml", timeout=120)
    rx.raise_for_status()
    return {
        "target_id": target_id, "status": "OK",
        "job_id": job_id, "xml": rx.text,
    }


@APP.local_entrypoint()
def main(
    fasta: str = "results/stage3/chai1_batch/top25.fasta",
    top_n: int = 7,
    email: str = "hxlgjhyg123@gmail.com",
    database: str = "uniref90",
    out_dir: str = "results/stage3/taxonomy/blast_ebi",
):
    # Read FASTA locally (no need to upload)
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    seqs = []
    with open(fasta) as f:
        cur_id, cur_seq = None, []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if cur_id is not None:
                    seqs.append((cur_id, "".join(cur_seq)))
                cur_id, cur_seq = line[1:].split()[0], []
            elif line:
                cur_seq.append(line)
        if cur_id is not None:
            seqs.append((cur_id, "".join(cur_seq)))
    seqs = seqs[:top_n]

    # Skip cached
    jobs = []
    for tid, seq in seqs:
        cached = out_path / f"{tid}.xml"
        if cached.exists() and cached.stat().st_size > 1024:
            print(f"  [CACHED] {tid}")
            continue
        jobs.append((tid, seq))

    print(f"  Dispatching {len(jobs)} EBI BLAST jobs via Modal "
          f"(db={database})")

    results = blast_ebi.map(
        [j[0] for j in jobs],
        [j[1] for j in jobs],
        [email] * len(jobs),
        [database] * len(jobs),
    )
    for r in results:
        if r["status"] == "OK":
            (out_path / f"{r['target_id']}.xml").write_text(r["xml"])
            print(f"  [OK] {r['target_id']}")
        else:
            print(f"  [{r['status']}] {r['target_id']} job_id={r.get('job_id','')}")

    print(f"\n[DONE] XMLs in {out_path}")


if __name__ == "__main__":
    print("Use `modal run scripts/stage3/blast_via_modal.py` to dispatch.")
