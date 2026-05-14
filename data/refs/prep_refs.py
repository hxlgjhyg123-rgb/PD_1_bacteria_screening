"""Generate PD-L1 reference structures for Stage 0.

Outputs three PDB files in this directory:
  - 5JDS_full.pdb       : 5JDS chain A (full PD-L1 ECD)
  - 5JDS_IgV.pdb        : 5JDS chain A residues 19-127 (IgV domain)
  - 5JDS_interface.pdb  : 5JDS residues at the PD-1 binding face (extracted via 4ZQK)

See spec docs/superpowers/specs/2026-05-14-stage0-stage1-bootstrap-design.md §4.
"""
from __future__ import annotations
import sys
from pathlib import Path
from datetime import datetime, timezone

import requests

RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"


def download_pdb(pdb_id: str, out_path: Path, timeout: int = 180) -> None:
    pdb_id = pdb_id.upper()
    url = RCSB_URL.format(pdb_id=pdb_id)
    r = requests.get(url, timeout=timeout)
    r.raise_for_status()
    text = r.text
    if not text.lstrip().startswith(("HEADER", "ATOM", "TITLE", "COMPND")):
        raise RuntimeError(f"Downloaded file for {pdb_id} does not look like a PDB (head: {text[:80]!r})")
    if "\nATOM " not in text:
        raise RuntimeError(f"Downloaded file for {pdb_id} has no ATOM records")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(text)
