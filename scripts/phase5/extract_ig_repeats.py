"""Track E: Extract all Pfam Ig-domain repeats from 5 big-adhesin gut homologs.

Uses pre-computed UHGG InterProScan annotations to identify domain boundaries.
Extracts each Ig domain (±10 aa flanks for AF3 folding stability) and writes
both a FASTA bundle and an AF3 web batch JSON per source protein.

For each Ig domain that passes AF3 ipTM >= 0.6 against PD-1 ECD, we have a
NEW gut-bacterial PD-L1 mimicry candidate at single-domain resolution.
"""
from __future__ import annotations
import json
from pathlib import Path
from typing import Iterator

import pandas as pd

# 5 big-adhesin UHGG hits from A0A919JMV3 homolog search (results/stage4/homologs/REPORT.md)
TARGETS = {
    "MGYG000001705_01184": ("Citrobacter portucalensis", 3729),
    "MGYG000045925_02455": ("Citrobacter portucalensis (sister)", 3736),
    "MGYG000001445_03342": ("Cedecea davisae", 1706),
    "MGYG000104746_03321": ("Enterobacter cancerogenus", 4010),
    "MGYG000001535_04011": ("Paenibacillus phocaensis", 352),
}

# Pfam IDs that are unambiguously Ig-fold family. (Gene3D 2.60.40.10 is the
# Ig-like fold superfamily but is broader and noisier, so we use Pfam-only.)
IG_PFAM = {
    "PF17936": "Bacterial Ig domain (Big-like)",
    "PF17963": "Bacterial Ig domain",
    "PF02368": "Big_2 (Bacterial Ig 2)",
    "PF02369": "Big_1 (Bacterial Ig 1)",
    "PF07523": "Big_3",
    "PF07679": "I-set",
    "PF07686": "V-set",
    "PF05790": "C2-set",
    "PF13927": "Ig 3",
    "PF13895": "Ig 2",
    "PF13855": "Ig 4",
    "PF00047": "Ig",
}

PD1_ECD = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)

INTERPROSCAN_TSV = Path("data/dbs/uhgp-90/uhgp-90_InterProScan.tsv")
UHGP_FAA = Path("data/dbs/uhgp-90/uhgp-90.faa")
OUT_DIR = Path("results/phase5/tracks_E_ig_repeats")


def iter_interpro_rows() -> Iterator[list[str]]:
    with INTERPROSCAN_TSV.open() as f:
        for line in f:
            yield line.rstrip("\n").split("\t")


def collect_ig_domains() -> pd.DataFrame:
    """Scan InterProScan TSV for Ig-family Pfam hits in our 5 target proteins."""
    rows = []
    for r in iter_interpro_rows():
        if len(r) < 9:
            continue
        protein_id = r[0]
        if protein_id not in TARGETS:
            continue
        analysis = r[3]
        sig_id = r[4]
        sig_desc = r[5]
        start = int(r[6])
        end = int(r[7])
        evalue = r[8]
        if analysis == "Pfam" and sig_id in IG_PFAM:
            rows.append({
                "protein_id": protein_id,
                "organism": TARGETS[protein_id][0],
                "protein_len": TARGETS[protein_id][1],
                "pfam_id": sig_id,
                "pfam_name": IG_PFAM[sig_id],
                "pfam_desc": sig_desc,
                "start": start,
                "end": end,
                "domain_len": end - start + 1,
                "evalue": evalue,
            })
    df = pd.DataFrame(rows)
    df = df.sort_values(["protein_id", "start"]).reset_index(drop=True)
    return df


def load_target_sequences() -> dict[str, str]:
    seqs = {}
    current_id = None
    current_chunks = []
    with UHGP_FAA.open() as f:
        for line in f:
            if line.startswith(">"):
                if current_id and current_id in TARGETS and current_chunks:
                    seqs[current_id] = "".join(current_chunks)
                current_id = line[1:].split()[0]
                current_chunks = []
            elif current_id in TARGETS and line.strip():
                current_chunks.append(line.strip())
        if current_id in TARGETS and current_chunks:
            seqs[current_id] = "".join(current_chunks)
    return seqs


def dedup_overlapping(df: pd.DataFrame, overlap_threshold: float = 0.5) -> pd.DataFrame:
    """For each protein, drop redundant overlapping Pfam annotations.

    Keep the lowest e-value when two Pfam hits cover >overlap_threshold of each
    other. (Two different Pfam families often annotate the same Ig domain.)
    """
    kept = []
    for protein_id in df["protein_id"].unique():
        protein_df = df[df["protein_id"] == protein_id].sort_values("evalue")
        accepted = []
        for _, row in protein_df.iterrows():
            keep = True
            for prev in accepted:
                overlap_start = max(row["start"], prev["start"])
                overlap_end = min(row["end"], prev["end"])
                if overlap_end >= overlap_start:
                    overlap_len = overlap_end - overlap_start + 1
                    min_dom = min(row["domain_len"], prev["domain_len"])
                    if overlap_len / min_dom > overlap_threshold:
                        keep = False
                        break
            if keep:
                accepted.append(row)
        kept.extend(accepted)
    return pd.DataFrame(kept).sort_values(["protein_id", "start"]).reset_index(drop=True)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Scanning InterProScan TSV ({INTERPROSCAN_TSV.stat().st_size/1e9:.1f} GB)...")
    df_raw = collect_ig_domains()
    print(f"  raw Ig-family hits across 5 targets: {len(df_raw)}")
    df = dedup_overlapping(df_raw)
    print(f"  after overlap dedup: {len(df)}")
    print(f"\nPer-protein domain count:")
    print(df.groupby("protein_id").size())

    print(f"\nLoading sequences from {UHGP_FAA}...")
    seqs = load_target_sequences()
    for tid in TARGETS:
        if tid in seqs:
            print(f"  {tid}: {len(seqs[tid])} aa")
        else:
            print(f"  {tid}: NOT FOUND")

    # Extract each domain with ±10 aa flanks
    fasta_lines = []
    af3_jobs = []
    domain_records = []
    flank = 10
    for _, row in df.iterrows():
        pid = row["protein_id"]
        if pid not in seqs:
            continue
        seq = seqs[pid]
        ig_start = max(1, row["start"] - flank)
        ig_end = min(len(seq), row["end"] + flank)
        ig_seq = seq[ig_start - 1:ig_end]
        domain_name = f"{pid}_{ig_start}-{ig_end}"
        fasta_lines.append(
            f">{domain_name} {row['organism']} {row['pfam_id']} {row['pfam_name']} "
            f"core={row['start']}-{row['end']} evalue={row['evalue']}"
        )
        fasta_lines.append(ig_seq)
        af3_jobs.append({
            "name": f"IgRpt_{domain_name.replace('-','_').replace('.','_')[:60]}",
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": PD1_ECD, "count": 1}},
                {"proteinChain": {"sequence": ig_seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })
        domain_records.append({
            **row.to_dict(),
            "extract_start": ig_start,
            "extract_end": ig_end,
            "extract_len": len(ig_seq),
            "af3_job_name": af3_jobs[-1]["name"],
        })

    (OUT_DIR / "extracted_domains.fasta").write_text("\n".join(fasta_lines) + "\n")
    pd.DataFrame(domain_records).to_csv(
        OUT_DIR / "big_adhesin_domains.tsv", sep="\t", index=False
    )

    # Split AF3 jobs into batches of 8 (AF3 daily quota safe)
    batches = [af3_jobs[i:i + 8] for i in range(0, len(af3_jobs), 8)]
    for i, batch in enumerate(batches, 1):
        (OUT_DIR / f"_batch_ig_repeats_part{i:02d}.json").write_text(
            json.dumps(batch, indent=2)
        )

    print(f"\n[OK] {len(af3_jobs)} Ig domains extracted")
    print(f"     {OUT_DIR/'extracted_domains.fasta'}")
    print(f"     {OUT_DIR/'big_adhesin_domains.tsv'}")
    print(f"     {len(batches)} AF3 batches ({OUT_DIR}/_batch_ig_repeats_partNN.json)")


if __name__ == "__main__":
    main()
