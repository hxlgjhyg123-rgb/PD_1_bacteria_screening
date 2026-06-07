"""Track D Stage 1' — build PD-1 query PDBs for symmetric mimicry pipeline.

Mirrors the Stage 0 PD-L1 reference preparation (`data/refs/prep_refs.py`)
but with PD-1 as the query target and PD-L1 as the binding partner.

Outputs three query structures:
  data/refs/PD1_full.pdb       — PD-1 ECD residues 34-150 (already exists)
  data/refs/PD1_IgV.pdb        — PD-1 IgV domain only (residues 34-127)
  data/refs/PD1_interface.pdb  — PD-1 interface residues only (5A heavy-atom
                                 contact to PD-L1 chain A in 4ZQK)
"""
from __future__ import annotations
from pathlib import Path
from typing import Set

from Bio.PDB import PDBParser, PDBIO, NeighborSearch, Select

REFS = Path("data/refs")
ZQK = REFS / "4ZQK_complex.pdb"
AFDB = REFS / "AF-Q15116-F1.pdb"
PD1_FULL = REFS / "PD1_full.pdb"           # alias for PD1_ECD.pdb (residues 34-150)
PD1_IGV = REFS / "PD1_IgV.pdb"             # residues 34-127
PD1_INTERFACE = REFS / "PD1_interface.pdb"  # residues contacting PD-L1


def get_interface_residues(complex_pdb: Path, pd1_chain: str = "B",
                           pdl1_chain: str = "A",
                           cutoff_A: float = 5.0) -> Set[int]:
    """Return PD-1 protein-residue numbers within cutoff of PD-L1.

    Excludes waters and other HETATMs (residue.id[0] != ' ').
    """
    s = PDBParser(QUIET=True).get_structure("4zqk", complex_pdb)[0]
    pdl1_atoms = [a for a in s[pdl1_chain].get_atoms() if a.element != "H"]
    ns = NeighborSearch(pdl1_atoms)
    contact = set()
    for r in s[pd1_chain]:
        # Skip HETATM (waters, ligands); standard residues have id[0] == ' '
        if r.id[0] != " ":
            continue
        for a in r:
            if a.element == "H":
                continue
            if ns.search(a.coord, cutoff_A):
                contact.add(r.id[1])
                break
    return contact


class ResidueRangeSelect(Select):
    def __init__(self, chain: str, residues: Set[int]):
        self.chain = chain
        self.residues = residues

    def accept_chain(self, chain):
        return chain.id == self.chain

    def accept_residue(self, residue):
        return residue.id[1] in self.residues


def write_subset(in_pdb: Path, out_pdb: Path, chain: str, residues: Set[int]):
    s = PDBParser(QUIET=True).get_structure("x", in_pdb)
    io = PDBIO()
    io.set_structure(s)
    io.save(str(out_pdb), ResidueRangeSelect(chain, residues))


def main():
    REFS.mkdir(parents=True, exist_ok=True)

    # 1. Verify PD1_full.pdb (alias of PD1_ECD.pdb, residues 34-150)
    if not PD1_FULL.exists():
        if (REFS / "PD1_ECD.pdb").exists():
            PD1_FULL.write_bytes((REFS / "PD1_ECD.pdb").read_bytes())
            print(f"[OK] copied PD1_ECD.pdb -> {PD1_FULL}")
        else:
            print(f"[!] Need PD1_ECD.pdb or AFDB AF-Q15116-F1.pdb residues 34-150")

    # 2. PD1 IgV-only: residues 34-127 (IgV domain end at PDB 4ZQK position)
    # PD-1 IgV ends around residue 127 (D-strand of IgV).
    write_subset(PD1_FULL, PD1_IGV, "A", set(range(34, 128)))
    print(f"[OK] {PD1_IGV} (residues 34-127, IgV domain only)")

    # 3. PD1 interface residues (5A heavy-atom contact to PD-L1 in 4ZQK)
    # Use chain B (PD-1) of 4ZQK, contact chain A (PD-L1).
    interface = get_interface_residues(ZQK, pd1_chain="B", pdl1_chain="A",
                                       cutoff_A=5.0)
    print(f"[*] PD-1 interface residues from 4ZQK (5A heavy-atom): "
          f"{len(interface)} residues = {sorted(interface)}")

    # PD-1 PDB numbering in 4ZQK = UniProt numbering (no offset)
    # since 4ZQK chain B uses UniProt-aligned numbering.
    # Write interface patch from PD1_full.pdb
    write_subset(PD1_FULL, PD1_INTERFACE, "A", interface)
    print(f"[OK] {PD1_INTERFACE} ({len(interface)} interface residues)")

    # Save interface residue list for use downstream
    (REFS / "PD1_canonical_interface_residues.txt").write_text(
        ",".join(str(r) for r in sorted(interface)) + "\n"
    )
    print(f"[OK] data/refs/PD1_canonical_interface_residues.txt "
          f"(comma-separated UniProt residue numbers)")


if __name__ == "__main__":
    main()
