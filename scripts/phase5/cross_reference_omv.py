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
PRIDE_API = "https://www.ebi.ac.uk/pride/ws/archive/v2"


def list_pride_files(project_id: str, page_size: int = 100) -> list[dict]:
    """Return PRIDE file metadata for a project (v2 API, paginated)."""
    all_files = []
    page = 0
    while True:
        url = f"{PRIDE_API}/projects/{project_id}/files"
        params = {"pageSize": page_size, "page": page}
        r = requests.get(url, params=params,
                         headers={"Accept": "application/json"}, timeout=60)
        r.raise_for_status()
        d = r.json()
        files = d.get("_embedded", {}).get("files") or d.get("files") or []
        if not files:
            break
        all_files.extend(files)
        # check pagination
        page_info = d.get("page", {})
        total_pages = page_info.get("totalPages", 1)
        if page + 1 >= total_pages:
            break
        page += 1
    return all_files


def pick_fasta_or_results(files: list[dict]) -> tuple[Optional[dict], str]:
    """Pick the best file to extract protein IDs from.

    Order of preference:
    1. *.fasta / *.fas / *.faa — protein sequence database
    2. proteinGroups*.txt — MaxQuant output (best for our use case)
    3. *.csv / *.xlsx supplementary results table
    4. *.mzid — protein identifications (parse-friendly)
    """
    exts_by_priority = [
        (".fasta", "fasta"), (".fas", "fasta"), (".faa", "fasta"),
        (".fasta.gz", "fasta"),
        ("proteingroups", "proteinGroups"),
        ("_proteins.txt", "proteins"), ("_proteins.csv", "proteins"),
        (".mzid", "mzid"), (".mzid.gz", "mzid"),
        (".xlsx", "supplementary"), (".xls", "supplementary"),
        (".csv", "supplementary"), (".tsv", "supplementary"),
    ]
    for ext_substr, kind in exts_by_priority:
        for f in files:
            name = (f.get("fileName") or f.get("name") or "").lower()
            if ext_substr in name:
                return f, kind
    return None, ""


def download_pride_file(file_meta: dict, dest: Path) -> Optional[Path]:
    name = file_meta.get("fileName") or file_meta.get("name")
    # v2 API stores download URL in publicFileLocations[].value
    url = None
    for loc in file_meta.get("publicFileLocations") or []:
        if "ftp" in (loc.get("name", "").lower()) or "http" in (loc.get("value", "")).lower():
            url = loc.get("value")
            break
    if not url:
        url = file_meta.get("downloadLink") or file_meta.get("publicURL")
    if not url:
        print(f"[!] No download URL in metadata for {name}")
        return None
    size_mb = (file_meta.get("fileSizeBytes") or 0) / 1e6
    print(f"[*] Downloading {name} ({size_mb:.1f} MB) from {url}")
    out = dest / name
    with requests.get(url, stream=True, timeout=600) as resp:
        resp.raise_for_status()
        with open(out, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=65536):
                fh.write(chunk)
    print(f"[OK] -> {out}")
    return out


def download_pride_fasta(project_id: str, dest: Path) -> Optional[Path]:
    """Try to download a FASTA-equivalent from the project.

    Returns the file path; caller is responsible for parsing protein IDs.
    """
    dest.mkdir(parents=True, exist_ok=True)
    files = list_pride_files(project_id)
    print(f"[*] PRIDE {project_id} has {len(files)} files")
    if not files:
        return None
    pick, kind = pick_fasta_or_results(files)
    if not pick:
        print(f"[!] No FASTA/proteinGroups/results file in PRIDE {project_id}.")
        print(f"    Available file extensions:")
        exts = {}
        for f in files:
            n = (f.get("fileName") or "").split(".")[-1].lower()
            exts[n] = exts.get(n, 0) + 1
        for k, v in sorted(exts.items(), key=lambda x: -x[1]):
            print(f"      .{k}: {v} file(s)")
        return None
    print(f"[*] Selected {pick.get('fileName')} (kind={kind})")
    return download_pride_file(pick, dest)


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
