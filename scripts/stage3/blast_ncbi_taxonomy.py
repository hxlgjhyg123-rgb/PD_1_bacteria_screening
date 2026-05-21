"""NCBI BLAST nr for top-N MGnify candidates (taxonomy assignment).

Submits each candidate as separate BLASTp job in parallel threads. Each job
takes ~3-8 min on NCBI servers. Saves XML per query and a summary TSV.

Output: results/stage3/taxonomy/blast_nr/<id>.xml,
        results/stage3/taxonomy/blast_nr_summary.tsv
"""
from __future__ import annotations
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


def blast_one(target_id: str, seq: str, out_dir: Path) -> tuple[str, str, list[dict]]:
    xml_path = out_dir / f"{target_id}.xml"
    if xml_path.exists() and xml_path.stat().st_size > 1024:
        return target_id, "CACHED", parse_xml(xml_path)
    try:
        handle = NCBIWWW.qblast(
            program="blastp", database="nr",
            sequence=f">{target_id}\n{seq}",
            hitlist_size=20, expect=0.001,
        )
        xml_path.write_text(handle.read())
        handle.close()
        return target_id, "OK", parse_xml(xml_path)
    except Exception as e:
        return target_id, f"ERROR: {e}", []


def parse_xml(xml_path: Path) -> list[dict]:
    hits = []
    with open(xml_path) as f:
        for record in NCBIXML.parse(f):
            for aln in record.alignments[:5]:
                for hsp in aln.hsps[:1]:
                    hits.append({
                        "title": aln.title,
                        "accession": aln.accession,
                        "length": aln.length,
                        "evalue": hsp.expect,
                        "pident": 100.0 * hsp.identities / hsp.align_length,
                        "qcov": 100.0 * hsp.align_length / record.query_length,
                    })
            break
    return hits


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fasta", default="results/stage3/chai1_batch/top25.fasta")
    p.add_argument("--top-n", type=int, default=7)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out-dir", default="results/stage3/taxonomy/blast_nr")
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = list(SeqIO.parse(args.fasta, "fasta"))[:args.top_n]
    print(f"[BLAST] Submitting {len(records)} jobs (workers={args.workers})")

    summary = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(blast_one, r.id, str(r.seq), out_dir): r.id for r in records}
        for fut in as_completed(futs):
            tid, status, hits = fut.result()
            top_hit = hits[0] if hits else {}
            print(f"  {tid}: {status} "
                  f"(top hit: {top_hit.get('title','none')[:70]} "
                  f"pident={top_hit.get('pident', 0):.1f}%)")
            summary.append({
                "target_id": tid, "status": status,
                "top_hit_title": top_hit.get("title", ""),
                "top_hit_accession": top_hit.get("accession", ""),
                "top_hit_pident": top_hit.get("pident", ""),
                "top_hit_qcov": top_hit.get("qcov", ""),
                "top_hit_evalue": top_hit.get("evalue", ""),
                "n_hits": len(hits),
            })

    summary_df = pd.DataFrame(summary)
    out_tsv = Path(args.out_dir).parent / "blast_nr_summary.tsv"
    summary_df.to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Wrote {out_tsv}")


if __name__ == "__main__":
    main()
