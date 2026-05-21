"""Parse EBI BLAST XMLs (EBIApplicationResult schema).

EBI XML: <EBIApplicationResult><SequenceSimilaritySearchResult>
           <hits><hit description="... Tax=Organism TaxID=12345 RepID=...">
                 <alignments><alignment><score/><bits/><expectation/>
                   <querySeq.../><matchSeq.../>...

Outputs: results/stage3/taxonomy/blast_ebi_summary.tsv with same columns as
the NCBI version (so consolidate_validation.py can merge either source).
"""
from __future__ import annotations
import argparse
import re
import sys
import time
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd
import requests

UNIPROT_TAX = "https://rest.uniprot.org/taxonomy"
NS = {"ebi": "http://www.ebi.ac.uk/schema"}
EUK_DOMAIN_HINTS = ("Eukaryota", "Metazoa", "Viridiplantae", "Fungi")


def parse_hit_desc(desc: str) -> dict:
    """Extract organism + TaxID from EBI hit description.
    Format: 'protein description n=N Tax=Organism Name TaxID=12345 RepID=...'
    """
    out = {"organism": "", "taxon_id": ""}
    m = re.search(r"\bTax=(.+?)(?:\s+TaxID=)", desc)
    if m:
        out["organism"] = m.group(1).strip()
    m = re.search(r"\bTaxID=(\d+)", desc)
    if m:
        out["taxon_id"] = m.group(1)
    return out


_DOM_CACHE: dict[str, str] = {}


DOMAIN_NAMES = ("Bacteria", "Archaea", "Eukaryota", "Viruses")


def resolve_domain(taxon_id: str) -> str:
    if not taxon_id:
        return ""
    if taxon_id in _DOM_CACHE:
        return _DOM_CACHE[taxon_id]
    for attempt in range(3):
        try:
            r = requests.get(f"{UNIPROT_TAX}/{taxon_id}.json", timeout=30)
            r.raise_for_status()
            d = r.json()
            lineage = d.get("lineage", [])
            # Scan lineage for a direct domain name match (any rank)
            for node in lineage:
                name = node.get("scientificName", "")
                if name in DOMAIN_NAMES:
                    _DOM_CACHE[taxon_id] = name
                    return name
            # Fallback: check by rank label
            for node in lineage:
                if node.get("rank") in ("superkingdom", "domain"):
                    name = node.get("scientificName", "")
                    _DOM_CACHE[taxon_id] = name
                    return name
            # Last fallback: top of lineage if it's a domain
            if lineage:
                top = lineage[-1].get("scientificName", "")
                if top in DOMAIN_NAMES:
                    _DOM_CACHE[taxon_id] = top
                    return top
            _DOM_CACHE[taxon_id] = ""
            return ""
        except Exception:
            if attempt == 2:
                _DOM_CACHE[taxon_id] = ""
                return ""
            time.sleep(2 ** attempt)


def parse_one_xml(xml_path: Path) -> dict:
    target_id = xml_path.stem
    try:
        tree = ET.parse(xml_path)
    except ET.ParseError as e:
        return {"target_id": target_id, "status": f"PARSE_ERROR: {e}"}
    root = tree.getroot()

    # Get query length
    qlen = ""
    for seq in root.iter(f"{{{NS['ebi']}}}sequence"):
        if seq.get("number") == "1":
            qlen = int(seq.get("length", "0"))
            break

    # Get top hit
    hits = list(root.iter(f"{{{NS['ebi']}}}hit"))
    if not hits:
        return {"target_id": target_id, "status": "NO_HITS",
                "query_len": qlen}
    top = hits[0]
    desc = top.get("description", "")
    hit_id = top.get("id", "")
    hit_len = int(top.get("length", "0"))
    aln_info = top.find(f"{{{NS['ebi']}}}alignments/{{{NS['ebi']}}}alignment")
    bits = float(aln_info.find(f"{{{NS['ebi']}}}bits").text)
    evalue = float(aln_info.find(f"{{{NS['ebi']}}}expectation").text)
    identity_elem = aln_info.find(f"{{{NS['ebi']}}}identity")
    pident = float(identity_elem.text) if identity_elem is not None else 0.0
    # EBI XML has no <alignLength> -- derive from querySeq start/end
    qseq = aln_info.find(f"{{{NS['ebi']}}}querySeq")
    qstart = int(qseq.get("start", "0"))
    qend = int(qseq.get("end", "0"))
    aln_len = max(0, qend - qstart + 1)
    qcov = 100.0 * aln_len / qlen if qlen else 0.0

    parsed = parse_hit_desc(desc)
    domain = resolve_domain(parsed["taxon_id"])
    is_euk = (
        domain in EUK_DOMAIN_HINTS
        and pident >= 40.0
        and qcov >= 70.0
    )
    return {
        "target_id": target_id,
        "status": "OK",
        "query_len": qlen,
        "top_hit_accession": hit_id,
        "top_hit_title": desc[:200],
        "top_hit_organism": parsed["organism"],
        "top_hit_taxon_id": parsed["taxon_id"],
        "top_hit_domain": domain,
        "top_hit_pident": round(pident, 2),
        "top_hit_qcov": round(qcov, 1),
        "top_hit_evalue": evalue,
        "top_hit_bits": bits,
        "is_eukaryotic_contam": is_euk,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--blast-dir", default="results/stage3/taxonomy/blast_ebi")
    p.add_argument("--out", default="results/stage3/taxonomy/blast_ebi_summary.tsv")
    args = p.parse_args()

    blast_dir = Path(args.blast_dir)
    xmls = sorted(blast_dir.glob("*.xml"))
    print(f"  Parsing {len(xmls)} EBI BLAST XML(s)")

    rows = []
    for xml in xmls:
        r = parse_one_xml(xml)
        flag = "  *** EUK CONTAM ***" if r.get("is_eukaryotic_contam") else ""
        print(f"  [{r['target_id']}] {r.get('top_hit_organism','?')} "
              f"({r.get('top_hit_domain','?')}) pid={r.get('top_hit_pident','?')}% "
              f"qcov={r.get('top_hit_qcov','?')}% E={r.get('top_hit_evalue','?')}"
              f"{flag}")
        rows.append(r)

    out_df = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out, sep="\t", index=False)
    print(f"\n[DONE] {args.out}")
    if "is_eukaryotic_contam" in out_df.columns:
        n_euk = int(out_df["is_eukaryotic_contam"].fillna(False).sum())
        print(f"  {n_euk}/{len(out_df)} flagged as eukaryotic contamination")


if __name__ == "__main__":
    main()
