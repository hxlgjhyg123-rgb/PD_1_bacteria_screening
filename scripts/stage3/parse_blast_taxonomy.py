"""Parse NCBI BLAST nr XMLs to extract organism + flag eukaryotic contamination.

For each completed XML in results/stage3/taxonomy/blast_nr/, extracts the top
hit's organism (from definition line, e.g., "uncharacterized protein [Homo sapiens]")
and resolves it to a domain (Bacteria/Archaea/Eukaryota/Viruses) by querying
NCBI taxonomy via UniProt's name lookup.

Flags `is_eukaryotic_contam` when top hit is Eukaryota AND pident>=40 AND qcov>=70.

Outputs results/stage3/taxonomy/blast_nr_summary.tsv (overwrites stale summary).
"""
from __future__ import annotations
import argparse
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests
from Bio.Blast import NCBIXML

UNIPROT_TAX = "https://rest.uniprot.org/taxonomy/search"
EUK_DOMAIN_HINTS = ("Eukaryota", "Metazoa", "Viridiplantae", "Fungi")


def parse_organism_from_title(title: str) -> str:
    """Extract organism from BLAST hit title.

    Handles two common formats:
      NCBI nr: '... [Organism Name]'
      EBI UniRef: '... n=10 Tax=Organism Name TaxID=12345 RepID=...'
    """
    m = re.search(r"\bTax=([^=]+?)\s+(?:TaxID=|RepID=|n=)", title)
    if m:
        return m.group(1).strip()
    m = re.findall(r"\[([^\[\]]+)\]", title)
    if m:
        return m[-1]
    return ""


def parse_taxid_from_title(title: str) -> str:
    m = re.search(r"\bTaxID=(\d+)", title)
    return m.group(1) if m else ""


_DOM_CACHE: dict[str, str] = {}


def resolve_domain(organism: str) -> str:
    if not organism:
        return ""
    if organism in _DOM_CACHE:
        return _DOM_CACHE[organism]
    for attempt in range(3):
        try:
            r = requests.get(UNIPROT_TAX,
                             params={"query": f'scientific:"{organism}"',
                                     "format": "json", "size": 1},
                             timeout=20)
            r.raise_for_status()
            results = r.json().get("results", [])
            if not results:
                _DOM_CACHE[organism] = ""
                return ""
            lineage = results[0].get("lineage", [])
            for node in lineage:
                if node.get("rank") in ("superkingdom", "domain"):
                    name = node.get("scientificName", "")
                    _DOM_CACHE[organism] = name
                    return name
            # Fallback: check first lineage name
            if lineage:
                first = lineage[0].get("scientificName", "")
                if first in ("Bacteria", "Archaea", "Eukaryota", "Viruses"):
                    _DOM_CACHE[organism] = first
                    return first
            _DOM_CACHE[organism] = ""
            return ""
        except Exception:
            if attempt == 2:
                _DOM_CACHE[organism] = ""
                return ""
            time.sleep(2 ** attempt)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--blast-dir", default="results/stage3/taxonomy/blast_nr")
    p.add_argument("--out", default="results/stage3/taxonomy/blast_nr_summary.tsv")
    p.add_argument("--euk-pident", type=float, default=40.0)
    p.add_argument("--euk-qcov", type=float, default=70.0)
    args = p.parse_args()

    blast_dir = Path(args.blast_dir)
    xmls = sorted(blast_dir.glob("*.xml"))
    print(f"  Parsing {len(xmls)} BLAST XML(s)")

    rows = []
    for xml in xmls:
        target_id = xml.stem
        with open(xml) as f:
            recs = list(NCBIXML.parse(f))
        if not recs:
            rows.append({"target_id": target_id, "status": "EMPTY"})
            continue
        rec = recs[0]
        if not rec.alignments:
            rows.append({"target_id": target_id, "status": "NO_HITS",
                         "query_len": rec.query_length})
            continue
        top = rec.alignments[0]
        hsp = top.hsps[0]
        pident = 100.0 * hsp.identities / hsp.align_length
        qcov = 100.0 * hsp.align_length / rec.query_length
        organism = parse_organism_from_title(top.title)
        domain = resolve_domain(organism)
        is_euk = (
            domain in EUK_DOMAIN_HINTS
            and pident >= args.euk_pident
            and qcov >= args.euk_qcov
        )
        rows.append({
            "target_id": target_id,
            "status": "OK",
            "query_len": rec.query_length,
            "top_hit_title": top.title[:200],
            "top_hit_accession": top.accession,
            "top_hit_organism": organism,
            "top_hit_domain": domain,
            "top_hit_pident": round(pident, 2),
            "top_hit_qcov": round(qcov, 1),
            "top_hit_evalue": hsp.expect,
            "is_eukaryotic_contam": is_euk,
        })
        print(f"  [{target_id}] {organism} ({domain}) pid={pident:.1f}% "
              f"qcov={qcov:.0f}% E={hsp.expect:.1e}"
              f"{'  *** EUK CONTAM ***' if is_euk else ''}")

    out_df = pd.DataFrame(rows)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"\n[DONE] {out_path}")
    if "is_eukaryotic_contam" in out_df.columns:
        n_euk = int(out_df["is_eukaryotic_contam"].sum())
        print(f"  {n_euk}/{len(out_df)} flagged as eukaryotic contamination")


if __name__ == "__main__":
    main()
