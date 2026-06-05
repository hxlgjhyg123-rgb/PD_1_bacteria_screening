"""Track A — cross-reference Tier S candidates against PRIDE-deposited OMV FASTAs.

Pulls a target PRIDE project's protein FASTA file via the PRIDE REST API,
builds an mmseqs2 db from our Tier S + Stage 4 Tier 2 candidates, searches
against the OMV FASTA, and reports hits with experimental OMV evidence.

Usage:
    python scripts/phase5/cross_reference_omv.py PXD051464

Default queries (Tier S + Phase 5 highlights):
    A0A941WGV7, A0A7W6HUA9, A0A919JMV3, A0A1L7CFB1
    + all 358 Stage 4 Tier 2 passes (from rescreen_v2.tsv)
"""
from __future__ import annotations
import subprocess
import sys
from pathlib import Path
from typing import Optional

import pandas as pd
import requests

WIN_DOWNLOADS = Path("/mnt/c/Users/30766/Downloads")
OUT_DIR = Path("results/phase5/tracks_A_omv")
PRIDE_API = "https://www.ebi.ac.uk/pride/ws/archive/v3/files/byProject"


def list_pride_files(project_id: str) -> list[dict]:
    """Return PRIDE file metadata for a project."""
    r = requests.get(f"{PRIDE_API}?accession={project_id}",
                     headers={"Accept": "application/json"}, timeout=60)
    r.raise_for_status()
    return r.json()


def download_pride_fasta(project_id: str, dest: Path) -> Optional[Path]:
    """Try to download a *.fasta or *.fasta.gz from the project."""
    dest.mkdir(parents=True, exist_ok=True)
    files = list_pride_files(project_id)
    fastas = [f for f in files
              if any(f.get("fileName","").lower().endswith(ext)
                     for ext in (".fasta", ".fasta.gz", ".fas", ".faa"))]
    if not fastas:
        print(f"[!] No FASTA in PRIDE {project_id}. Available file types:")
        types = {f.get("fileName","").split(".")[-1] for f in files}
        print(f"    {types}")
        return None
    f = fastas[0]
    url = (f.get("publicFileLocations", [{}])[0]
              .get("value") or f.get("downloadLink"))
    if not url:
        print(f"[!] No download URL in metadata")
        return None
    print(f"[*] Downloading {f['fileName']} ({f.get('fileSizeBytes',0)/1e6:.1f} MB)")
    out = dest / f["fileName"]
    with requests.get(url, stream=True, timeout=600) as resp:
        resp.raise_for_status()
        with open(out, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=65536):
                fh.write(chunk)
    print(f"[OK] -> {out}")
    return out


def build_query_fasta() -> Path:
    """Build query FASTA from Tier S + Tier 2 candidates."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rescreen = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    seqs = dict(zip(manifest["target_id"], manifest["sequence"]))

    tier2_pass_ids = rescreen[rescreen["tier2_pass"] == True]["target_id"].tolist()
    lines = []
    for tid in tier2_pass_ids:
        seq = seqs.get(tid)
        if seq and not (isinstance(seq, float) and pd.isna(seq)):
            lines.append(f">{tid}")
            lines.append(seq)
    fp = OUT_DIR / "queries.fasta"
    fp.write_text("\n".join(lines) + "\n")
    print(f"[OK] {len(lines)//2} query sequences -> {fp}")
    return fp


def search_mmseqs(query_fa: Path, target_fa: Path, project_id: str,
                  min_seq_id: float = 0.40) -> Path:
    """Run mmseqs2 easy-search query_fa vs target_fa.

    min_seq_id default 0.40 — for OMV cross-reference, we want strong matches
    (clear orthologs / identicals), not distant homologs.
    """
    out_m8 = OUT_DIR / f"{project_id}_hits.m8"
    tmp = OUT_DIR / f"tmp_{project_id}"
    cmd = ["mmseqs", "easy-search", str(query_fa), str(target_fa),
           str(out_m8), str(tmp),
           "--min-seq-id", str(min_seq_id),
           "-s", "7.5", "-e", "0.001",
           "--format-output",
           "query,target,pident,alnlen,evalue,bits,qcov,tcov",
           "--threads", "6"]
    print(f"[*] Running mmseqs: {' '.join(cmd[:5])} ...")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"[!] mmseqs failed: {r.stderr[-500:]}")
        return out_m8
    return out_m8


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        print("\nDefault target: PXD051464 (Wei 2024 P. distasonis OMV)")
        project = "PXD051464"
    else:
        project = sys.argv[1]

    target_dir = OUT_DIR / project
    fa = download_pride_fasta(project, target_dir)
    if not fa:
        print(f"[!] Cannot proceed without OMV FASTA.")
        print(f"    Manual workaround: visit "
              f"https://www.ebi.ac.uk/pride/archive/projects/{project}, "
              f"download the protein FASTA, place in {target_dir}/, then re-run.")
        return

    query_fa = build_query_fasta()
    hits_m8 = search_mmseqs(query_fa, fa, project)

    if not hits_m8.exists() or hits_m8.stat().st_size == 0:
        print(f"[!] No hits in {hits_m8}. May be expected — A0A941WGV7-like "
              f"sequences not in this OMV proteome.")
        return

    hits = pd.read_csv(hits_m8, sep="\t", header=None,
                       names=["query", "target", "pident", "alnlen", "evalue",
                              "bits", "qcov", "tcov"])
    print(f"\n=== Hits in {project} ({len(hits)} total) ===")
    print(hits.sort_values("evalue").head(20).to_string(index=False))

    # Annotate Tier S hits specifically
    tier_s = {"AF-A0A941WGV7-F1-model_v6",
              "AF-A0A7W6HUA9-F1-model_v6_ctrl",
              "AF-A0A919JMV3-F1-model_v6",
              "AF-A0A1L7CFB1-F1-model_v6"}
    tier_s_hits = hits[hits["query"].isin(tier_s)]
    print(f"\n=== Tier S candidate hits ({len(tier_s_hits)}) ===")
    if not tier_s_hits.empty:
        print(tier_s_hits.to_string(index=False))
    else:
        print("(none — Tier S candidates not detected in this OMV proteome)")

    summary = OUT_DIR / f"{project}_summary.md"
    summary.write_text(
        f"# OMV cross-reference: {project}\n\n"
        f"Query: {(query_fa.stat().st_size/1024):.1f} KB FASTA "
        f"({sum(1 for L in query_fa.read_text().splitlines() if L.startswith('>'))} sequences)\n"
        f"Target: PRIDE {project}\n"
        f"Hits: {len(hits)} (min seq id 40%)\n"
        f"Tier S hits: {len(tier_s_hits)}\n"
    )
    print(f"\n[OK] Summary -> {summary}")


if __name__ == "__main__":
    main()
