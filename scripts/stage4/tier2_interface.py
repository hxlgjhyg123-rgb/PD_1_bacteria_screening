"""Tier 2 pure functions: interface residue analysis + spatial overlap + gate.

This module exposes three functions (added incrementally across tasks):
  - interface_pd1_residues  (Task 4)
  - spatial_overlap_with_pdl1  (Task 5 — not yet implemented)
  - tier2_gate  (Task 6 — not yet implemented)
"""
from __future__ import annotations
from typing import Tuple
from Bio.PDB import PDBParser, NeighborSearch

CANONICAL_PD1_TO_PDL1 = {66, 68, 78, 85, 86, 131, 132, 134, 136}
BROAD_PD1_TO_PDL1 = {64, 66, 68, 74, 75, 76, 77, 78, 84, 85, 86, 87, 88,
                     120, 121, 122, 124, 126, 128, 130, 131, 132, 133, 134, 135, 136}

_parser = PDBParser(QUIET=True)


def interface_pd1_residues(
    pdb_path: str,
    pd1_chain: str = "A",
    query_chain: str = "B",
    pd1_uniprot_offset: int = 24,
    cutoff_A: float = 4.5,
) -> Tuple[list[int], list[int]]:
    """Return (pd1_uniprot_residues, query_pdb_residues) at the interface.

    Parameters
    ----------
    pdb_path:
        Path to a multimer PDB (two chains).
    pd1_chain:
        Chain ID for PD-1 in the PDB.
    query_chain:
        Chain ID for the bacterial candidate in the PDB.
    pd1_uniprot_offset:
        PDB resseq + offset = UniProt residue number.
        For constructs starting at UniProt residue 25, offset = 24.
    cutoff_A:
        Heavy-atom contact distance threshold in Angstroms.

    Returns
    -------
    (pd1_uniprot_residues, query_pdb_residues)
        Both are sorted lists of integer residue numbers.
        pd1_uniprot_residues are mapped to UniProt Q15116 numbering.
        query_pdb_residues are raw PDB resseq numbers.
    """
    model = _parser.get_structure("x", pdb_path)[0]
    pd1_residues = list(model[pd1_chain])
    query_residues = list(model[query_chain])

    # Build neighbor search index on all PD-1 heavy atoms
    pd1_atoms = [a for r in pd1_residues for a in r if a.element != "H"]
    ns = NeighborSearch(pd1_atoms)

    pd1_iface: set[int] = set()
    q_iface: set[int] = set()

    for r in query_residues:
        for a in r:
            if a.element == "H":
                continue
            neighbors = ns.search(a.coord, cutoff_A)
            for nb in neighbors:
                pd1_iface.add(nb.get_parent().id[1])
                q_iface.add(r.id[1])

    return (
        sorted(i + pd1_uniprot_offset for i in pd1_iface),
        sorted(q_iface),
    )
