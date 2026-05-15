"""Shared PDB I/O helpers for Stage 3 (and Stage 4)."""
from __future__ import annotations
from pathlib import Path

_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}


def truncate_pdb_to_range(
    src_pdb: Path,
    dst_pdb: Path,
    chain: str,
    res_start: int,
    res_end: int,
) -> int:
    """Write a new PDB containing only ATOM/HETATM lines for [res_start, res_end] in chain.
    Returns number of ATOM records written.
    """
    n = 0
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    with src_pdb.open() as fin, dst_pdb.open("w") as fout:
        for line in fin:
            if line.startswith(("ATOM", "HETATM")):
                if len(line) < 27:
                    continue
                if line[21] != chain:
                    continue
                try:
                    resseq = int(line[22:26].strip())
                except ValueError:
                    continue
                if res_start <= resseq <= res_end:
                    fout.write(line)
                    n += 1
            elif line.startswith(("HEADER", "TITLE", "REMARK", "CRYST1")):
                fout.write(line)
        fout.write("END\n")
    return n


def extract_chain_residues(pdb_path: Path, chain: str) -> list[tuple[int, str]]:
    """Return list of (resseq, one_letter_aa) for CA atoms in chain, in order."""
    residues = []
    seen = set()
    for line in pdb_path.read_text(errors="replace").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        if len(line) < 27:
            continue
        atom_name = line[12:16].strip()
        if atom_name != "CA":
            continue
        if line[21] != chain:
            continue
        try:
            resseq = int(line[22:26].strip())
        except ValueError:
            continue
        if resseq in seen:
            continue
        seen.add(resseq)
        resname = line[17:20].strip().upper()
        residues.append((resseq, _AA3_TO_1.get(resname, "X")))
    return residues
