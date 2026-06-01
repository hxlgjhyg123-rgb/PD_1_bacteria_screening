"""Tier 2 pure functions: interface residue analysis + spatial overlap + gate.

This module exposes three functions (added incrementally across tasks):
  - interface_pd1_residues  (Task 4)
  - spatial_overlap_with_pdl1  (Task 5 — not yet implemented)
  - tier2_gate  (Task 6 — not yet implemented)
"""
from __future__ import annotations
from typing import Tuple
import numpy as np
from Bio.PDB import PDBParser, NeighborSearch, Superimposer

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


_AA3to1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
           "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
           "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
           "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def _seq_of(chain) -> str:
    return "".join(_AA3to1.get(r.resname, "X") for r in chain if r.id[0] == " ")


def spatial_overlap_with_pdl1(
    pred_pdb: str,
    pred_pd1_chain: str,
    pred_query_chain: str,
    ref_4zqk: str,
    ref_pd1_chain: str,
    ref_pdl1_chain: str,
    cutoff_A: float = 5.0,
) -> float:
    """% of pred-query Cα within cutoff_A of any 4ZQK PD-L1 Cα,
    after superposing pred PD-1 chain onto 4ZQK PD-1 chain."""
    pred = _parser.get_structure("p", pred_pdb)[0]
    ref = _parser.get_structure("r", ref_4zqk)[0]
    rs = _seq_of(ref[ref_pd1_chain])
    ps = _seq_of(pred[pred_pd1_chain])
    # sequence alignment by sliding window (PD-1 is short, exact substring match likely)
    best_k, best_m = -1, 0
    for k in range(-5, len(ps) - len(rs) + 5):
        m = sum(1 for i, c in enumerate(rs)
                if 0 <= k + i < len(ps) and ps[k + i] == c)
        if m > best_m:
            best_m, best_k = m, k
    if best_m / len(rs) < 0.4:
        raise ValueError(f"poor PD-1 alignment: {best_m}/{len(rs)} matches")
    # build Cα pairs
    ref_res = list(ref[ref_pd1_chain])
    pred_res = list(pred[pred_pd1_chain])
    pairs = []
    for i, c in enumerate(rs):
        j = best_k + i
        if not (0 <= j < len(pred_res)) or ps[j] != c:
            continue
        if "CA" in ref_res[i] and "CA" in pred_res[j]:
            pairs.append((ref_res[i]["CA"], pred_res[j]["CA"]))
    sup = Superimposer()
    sup.set_atoms([a for a, _ in pairs], [b for _, b in pairs])
    # apply transform to ALL pred atoms
    sup.apply([a for c in pred for r in c for a in r])
    # nearest-distance from each query Cα to nearest PD-L1 Cα
    query_ca = [r["CA"].coord for r in pred[pred_query_chain] if "CA" in r]
    pdl1_ca = [r["CA"].coord for r in ref[ref_pdl1_chain] if "CA" in r]
    if not query_ca or not pdl1_ca:
        return 0.0
    dists = [min(np.linalg.norm(q - p) for p in pdl1_ca) for q in query_ca]
    return 100.0 * sum(1 for d in dists if d < cutoff_A) / len(dists)


def tier2_gate(row: dict, iptm_threshold: float = 0.6,
               canonical_hit_min: int = 3,
               spatial_overlap_min: float = 50.0) -> bool:
    """Spec 4.2 combined gate (Plan B variant).

    Pass = boltz_iptm >= iptm_threshold
           AND (af2_iptm absent OR af2_iptm >= iptm_threshold)
           AND (canonical_hits >= 3 OR spatial_overlap_pct >= 50)

    AF2 became optional at Tier 1 after AF2-Multimer on Modal A10G was found
    unworkable (subprocess timeouts even with 1 model × 3 recycles). The
    cross-tool consensus is recovered via AF3 web at Tier 3. When af2_iptm is
    provided AND non-None it must still meet the threshold (back-compat).
    """
    bz = row.get("boltz_iptm")
    if bz is None:
        return False
    try:
        if float(bz) < iptm_threshold:
            return False
    except (TypeError, ValueError):
        return False
    af2 = row.get("af2_iptm")
    if af2 is not None:
        try:
            if float(af2) < iptm_threshold:
                return False
        except (TypeError, ValueError):
            return False
    ch = row.get("canonical_hits", 0) or 0
    so = row.get("spatial_overlap_pct", 0) or 0
    return (ch >= canonical_hit_min) or (so >= spatial_overlap_min)
