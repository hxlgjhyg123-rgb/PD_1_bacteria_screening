"""Parse EBI BLAST XMLs and fill blast_organism/blast_domain/blast_pident in rescreen_v2.tsv.

BLAST XMLs are produced by Modal-forwarded EBI BLAST via
`scripts/stage3/blast_via_modal.py`. Rows flagged Eukaryota in the top hit are
demoted to curated_keep=False (filter out eukaryotic contamination).
"""
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

NS = {"e": "http://www.ebi.ac.uk/schema"}
# Keywords that strongly signal eukaryotic origin in the top BLAST hit description
EUK_KEYWORDS = {
    "oyster", "coral", "copepod", "crassostrea", "tigriopus", "desmophyllum",
    "drosophila", "danio", "mus musculus", "homo sapiens", "fungal", "fungus",
    "plant", "arabidopsis", "rice", "mosquito", "sponge", "mollusc",
}


def parse_xml(path: Path) -> dict:
    """Return {organism, domain, pident} from top BLAST hit."""
    root = ET.parse(path).getroot()
    hits = root.findall(".//e:hit", NS)
    if not hits:
        return {"organism": "no_hit", "domain": "unknown", "pident": 0.0}
    top = hits[0]
    desc_raw = top.get("description") or ""
    desc_lower = desc_raw.lower()
    organism = ""
    if "Tax=" in desc_raw:
        organism = desc_raw.split("Tax=")[1].split("TaxID=")[0].strip()
    domain = "Eukaryota" if any(e in desc_lower for e in EUK_KEYWORDS) else "Bacteria"
    id_el = top.find(".//e:identity", NS)
    pident = float(id_el.text) if (id_el is not None and id_el.text) else 0.0
    return {"organism": organism, "domain": domain, "pident": pident}


def main():
    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    blast_dir = Path("results/stage4/blast")
    if not blast_dir.exists():
        print(f"no BLAST dir at {blast_dir}; run scripts/stage3/blast_via_modal.py first")
        return
    xmls = list(blast_dir.glob("*.xml"))
    print(f"found {len(xmls)} BLAST XMLs")
    n_euk = 0
    for xml in xmls:
        tid = xml.stem
        parsed = parse_xml(xml)
        mask = df["target_id"] == tid
        if not mask.any():
            print(f"  [skip] {tid}: not in rescreen_v2.tsv")
            continue
        df.loc[mask, "blast_organism"] = parsed["organism"]
        df.loc[mask, "blast_domain"] = parsed["domain"]
        df.loc[mask, "blast_pident"] = parsed["pident"]
        if parsed["domain"] == "Eukaryota":
            n_euk += 1

    # Flag eukaryotic contaminants in curated_keep
    euk_mask = df["blast_domain"] == "Eukaryota"
    df.loc[euk_mask, "curated_keep"] = False
    df.to_csv("results/stage4/rescreen_v2.tsv", sep="\t", index=False)
    print(f"\n[OK] flagged {n_euk} eukaryotic contaminants (curated_keep=False)")
    print(f"     final curated_keep: {df['curated_keep'].sum()}")


if __name__ == "__main__":
    main()
