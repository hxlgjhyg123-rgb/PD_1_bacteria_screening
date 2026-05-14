"""Parse one raw Foldseek web tool TSV into a standardized schema.

Standardized columns: target_id, raw_tm_score, seq_identity, aln_length, organism, source_db, hit_rank
"""
from __future__ import annotations
import argparse
import re
from pathlib import Path

import pandas as pd

# Map source column aliases -> canonical name. First match wins.
COLUMN_ALIASES = {
    "target_id": ["target", "tname", "target_id", "subject"],
    # `prob` is the Foldseek probability returned by search.foldseek.com API
    # (bounded 0-1, like TM-score). When TSV is from web manual download, the
    # column is usually alntmscore/tmscore.
    "raw_tm_score": ["alntmscore", "tmscore", "tmalign_tmscore", "qtmscore", "ttmscore", "prob"],
    "seq_identity": ["fident", "pident", "seq_identity", "seqid"],
    "aln_length": ["alnlen", "aln_length", "length", "alnlength"],
    "organism": ["taxname", "organism", "taxonname"],
}


def _find_col(canonical: str, header: list[str]) -> str | None:
    for alias in COLUMN_ALIASES[canonical]:
        if alias in header:
            return alias
    return None


def infer_source_db(target_id: str) -> str:
    if re.match(r"^AF-[A-Z0-9]+(?:-\d+)?-F\d+", target_id):
        return "AFDB"
    if re.match(r"^MGYP\d+", target_id):
        return "MGnify"
    if re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$", target_id) or re.match(
        r"^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$", target_id
    ):
        return "UniProt"
    return "Unknown"


def parse(src: Path, out_tsv: Path) -> pd.DataFrame:
    src = Path(src)
    df = pd.read_csv(src, sep="\t")
    header = list(df.columns)

    target_col = _find_col("target_id", header)
    if target_col is None:
        raise ValueError(
            f"No target column in {src.name}. Expected one of {COLUMN_ALIASES['target_id']}, "
            f"got {header}"
        )

    out = pd.DataFrame()
    out["target_id"] = df[target_col].astype(str)
    for canonical in ["raw_tm_score", "seq_identity", "aln_length", "organism"]:
        col = _find_col(canonical, header)
        if col is None:
            out[canonical] = pd.NA
        else:
            out[canonical] = df[col]
    out["source_db"] = out["target_id"].map(infer_source_db)
    out["hit_rank"] = range(1, len(out) + 1)

    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("input_tsv")
    p.add_argument("output_tsv")
    args = p.parse_args()
    df = parse(Path(args.input_tsv), Path(args.output_tsv))
    print(f"Parsed {len(df)} hits -> {args.output_tsv}")


if __name__ == "__main__":
    main()
