"""Generate PD-L1 reference structures for Stage 0.

Outputs three PDB files in this directory:
  - PDL1_full.pdb       : human PD-L1 ECD (residues 19-238), from AFDB AF-Q9NZQ7-F1
                          (5JDS only contains IgV — see decision log 2026-05-14)
  - PDL1_IgV.pdb        : 5JDS chain A residues 19-127 (IgV domain, experimental 1.7 A)
  - PDL1_interface.pdb  : 5JDS residues at the PD-1 binding face (mapped via 4ZQK)

See spec docs/superpowers/specs/2026-05-14-stage0-stage1-bootstrap-design.md §4.
"""
from __future__ import annotations
import sys
from pathlib import Path
from datetime import datetime, timezone

import requests

RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
AFDB_URL = "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v{version}.pdb"


def download_pdb(pdb_id: str, out_path: Path, timeout: int = 180, retries: int = 3) -> None:
    import time
    pdb_id = pdb_id.upper()
    url = RCSB_URL.format(pdb_id=pdb_id)
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=timeout)
            r.raise_for_status()
            text = r.text
            if not text.lstrip().startswith(("HEADER", "ATOM", "TITLE", "COMPND")):
                raise RuntimeError(f"Downloaded file for {pdb_id} does not look like a PDB (head: {text[:80]!r})")
            if "\nATOM " not in text:
                raise RuntimeError(f"Downloaded file for {pdb_id} has no ATOM records")
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(text)
            return
        except (requests.exceptions.HTTPError, RuntimeError) as e:
            raise  # 4xx/5xx or bad content — don't retry
        except Exception as e:
            last_exc = e
            time.sleep(2 ** attempt)
    raise RuntimeError(f"download_pdb({pdb_id}) failed after {retries} retries: {last_exc}")


def download_afdb(accession: str, out_path: Path, version: int = 6, timeout: int = 180, retries: int = 3) -> None:
    """Download an AlphaFold DB predicted structure for a UniProt accession.
    Falls back to earlier versions if the requested version is missing."""
    import time
    last_exc: Exception | None = None
    versions_to_try = [version, 4, 3] if version >= 6 else [version]
    for v in versions_to_try:
        url = AFDB_URL.format(accession=accession, version=v)
        for attempt in range(retries):
            try:
                r = requests.get(url, timeout=timeout)
                if r.status_code == 404:
                    break  # try next version
                r.raise_for_status()
                text = r.text
                if "\nATOM " not in text:
                    raise RuntimeError(f"AFDB {accession} v{v} has no ATOM records")
                out_path.parent.mkdir(parents=True, exist_ok=True)
                out_path.write_text(text)
                return
            except (requests.exceptions.HTTPError, RuntimeError):
                raise
            except Exception as e:
                last_exc = e
                time.sleep(2 ** attempt)
    raise RuntimeError(f"download_afdb({accession}) failed (tried versions {versions_to_try}): {last_exc}")


from Bio.PDB import PDBParser, PDBIO, Select


class _ChainSelect(Select):
    def __init__(self, chain_id: str):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        if residue.id[0] != " ":
            return 0
        return 1


def _write_with_header(in_pdb: Path, out_pdb: Path, header_lines: list[str]) -> None:
    body = in_pdb.read_text()
    header = "\n".join(header_lines) + "\n"
    out_pdb.write_text(header + body)


def extract_chain(src_pdb: Path, chain_id: str, out_pdb: Path, header_note: str) -> int:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    if chain_id not in {c.id for c in model.get_chains()}:
        raise ValueError(f"Chain {chain_id} not found in {src_pdb}")
    chain = model[chain_id]
    residues = [r for r in chain.get_residues() if r.id[0] == " "]
    if not residues:
        raise RuntimeError(f"No standard residues in chain {chain_id} of {src_pdb}")

    io = PDBIO()
    io.set_structure(structure)
    tmp = out_pdb.with_suffix(".tmp.pdb")
    io.save(str(tmp), _ChainSelect(chain_id))

    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    header_lines = [
        f"REMARK 999 SOURCE_PDB {src_pdb.stem}",
        f"REMARK 999 CHAIN {chain_id}",
        f"REMARK 999 N_RESIDUES {len(residues)}",
        f"REMARK 999 NOTE {header_note}",
        f"REMARK 999 GENERATED {timestamp}",
    ]
    _write_with_header(tmp, out_pdb, header_lines)
    tmp.unlink()
    return len(residues)


from Bio.PDB.NeighborSearch import NeighborSearch


def _count_standard_residues(chain) -> int:
    return sum(1 for r in chain.get_residues() if r.id[0] == " ")


def _parse_compnd_chain_map(pdb_text: str) -> list[tuple[str, list[str]]]:
    """Parse COMPND records into [(molecule_name, [chain_ids])]. Empty if absent."""
    compnd_lines = [ln[10:].rstrip() for ln in pdb_text.split("\n") if ln.startswith("COMPND")]
    body = " ".join(compnd_lines)
    result = []
    cur_name = None
    cur_chains: list[str] = []
    for token in body.split(";"):
        token = token.strip()
        if not token:
            continue
        if token.startswith("MOL_ID"):
            if cur_name is not None:
                result.append((cur_name, cur_chains))
            cur_name, cur_chains = None, []
        elif token.startswith("MOLECULE:"):
            cur_name = token.split(":", 1)[1].strip()
        elif token.startswith("CHAIN:"):
            cur_chains = [c.strip() for c in token.split(":", 1)[1].split(",") if c.strip()]
    if cur_name is not None:
        result.append((cur_name, cur_chains))
    return result


def identify_complex_chains(src_pdb: Path) -> tuple[str, str]:
    """Return (pdl1_chain_id, pd1_chain_id). Uses COMPND parsing first; falls back
    to chain-length heuristic for full-ECD complexes."""
    pdb_text = Path(src_pdb).read_text()
    pdl1_chain: str | None = None
    pd1_chain: str | None = None
    for name, chains in _parse_compnd_chain_map(pdb_text):
        upper = name.upper()
        is_pdl1 = ("LIGAND 1" in upper) or ("PD-L1" in upper) or ("B7-H1" in upper) or ("B7 HOMOLOG 1" in upper)
        is_pd1 = (not is_pdl1) and (
            "PROGRAMMED CELL DEATH PROTEIN 1" in upper or "PD-1" in upper or upper.endswith("HPD-1")
        )
        if is_pdl1 and chains and pdl1_chain is None:
            pdl1_chain = chains[0]
        elif is_pd1 and chains and pd1_chain is None:
            pd1_chain = chains[0]
    if pdl1_chain and pd1_chain and pdl1_chain != pd1_chain:
        return pdl1_chain, pd1_chain

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    chains = [(c.id, _count_standard_residues(c)) for c in model.get_chains() if _count_standard_residues(c) >= 80]
    if len(chains) < 2:
        raise RuntimeError(f"Expected 2+ protein chains in {src_pdb}, got {chains}")
    chains.sort(key=lambda x: -x[1])
    return chains[0][0], chains[1][0]


from Bio.PDB.Superimposer import Superimposer


def _ca_atoms_by_resnum(chain):
    out = {}
    for residue in chain.get_residues():
        if residue.id[0] != " ":
            continue
        if "CA" in residue:
            out[residue.id[1]] = residue["CA"]
    return out


def map_residues_via_superposition(
    src_a_pdb: Path, chain_a: str,
    src_b_pdb: Path, chain_b: str,
    residues_a: list[int],
) -> tuple[dict[int, int], float]:
    """Identity-map residues_a from chain_a to chain_b, validated by Cα RMSD.

    Both PDBs are assumed to use the same UniProt residue numbering (same
    protein, same UniProt entry — true for 4ZQK and 5JDS PD-L1). The
    superposition exists only to compute RMSD as a sanity check that we're
    actually working with the same protein. Mapping is identity for residues
    present in both structures; residues missing in chain_b are skipped (not
    fatal — flexible loops sometimes drop from crystallography).
    """
    parser = PDBParser(QUIET=True)
    sa = parser.get_structure("a", str(src_a_pdb))
    sb = parser.get_structure("b", str(src_b_pdb))
    chain_a_obj = next(sa.get_models())[chain_a]
    chain_b_obj = next(sb.get_models())[chain_b]
    ca_a = _ca_atoms_by_resnum(chain_a_obj)
    ca_b = _ca_atoms_by_resnum(chain_b_obj)
    shared = sorted(set(ca_a) & set(ca_b))
    if len(shared) < 50:
        raise RuntimeError(f"Only {len(shared)} shared Cα residues; refusing to superimpose")
    sup = Superimposer()
    sup.set_atoms([ca_b[r] for r in shared], [ca_a[r] for r in shared])
    rmsd = float(sup.rms)

    mapping: dict[int, int] = {}
    for r in residues_a:
        if r in ca_b:
            mapping[r] = r
    if not mapping:
        raise RuntimeError(
            f"None of residues {residues_a} in {src_a_pdb} are present in chain {chain_b} "
            f"of {src_b_pdb} — numbering mismatch?"
        )
    return mapping, rmsd


class _ResidueListSelect(Select):
    def __init__(self, chain_id: str, residue_numbers):
        self.chain_id = chain_id
        self.residue_numbers = set(residue_numbers)

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        if residue.id[0] != " ":
            return 0
        return residue.id[1] in self.residue_numbers


def extract_residues_by_number_list(
    src_pdb: Path, chain_id: str, residue_numbers: list[int],
    out_pdb: Path, header_note: str,
) -> int:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    found = [
        r for r in model[chain_id].get_residues()
        if r.id[0] == " " and r.id[1] in set(residue_numbers)
    ]
    if not found:
        raise RuntimeError(f"None of residues {residue_numbers} found in chain {chain_id}")

    io = PDBIO()
    io.set_structure(structure)
    tmp = out_pdb.with_suffix(".tmp.pdb")
    io.save(str(tmp), _ResidueListSelect(chain_id, residue_numbers))

    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    header_lines = [
        f"REMARK 999 SOURCE_PDB {src_pdb.stem}",
        f"REMARK 999 CHAIN {chain_id}",
        f"REMARK 999 RES_LIST {','.join(map(str, residue_numbers))}",
        f"REMARK 999 N_RESIDUES {len(found)}",
        f"REMARK 999 NOTE {header_note}",
        f"REMARK 999 GENERATED {timestamp}",
    ]
    _write_with_header(tmp, out_pdb, header_lines)
    tmp.unlink()
    return len(found)


def main(out_dir: Path = Path("data/refs")) -> None:
    """Generate three PD-L1 reference PDBs.

    Sources (after CHECKPOINT A audit on 2026-05-14):
      - PDL1_full.pdb: AFDB AF-Q9NZQ7-F1 residues 19-238 (mature ECD: IgV+IgC).
                       Experimental structures 5JDS/5O45 are both IgV-only.
      - PDL1_IgV.pdb: 5JDS chain A residues 19-127 (1.7 A experimental).
      - PDL1_interface.pdb: 5JDS chain A interface residues (mapped via 4ZQK).
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tmpdir = out_dir / ".tmp"
    tmpdir.mkdir(exist_ok=True)

    pdb_5jds = tmpdir / "5JDS.pdb"
    pdb_4zqk = tmpdir / "4ZQK.pdb"
    pdb_afdb = tmpdir / "AF-Q9NZQ7-F1.pdb"
    download_pdb("5JDS", pdb_5jds)
    download_pdb("4ZQK", pdb_4zqk)
    download_afdb("Q9NZQ7", pdb_afdb)

    n_full = extract_residue_range(
        pdb_afdb, "A", 19, 238, out_dir / "PDL1_full.pdb",
        header_note="full PD-L1 ECD (IgV+IgC) from AFDB AF-Q9NZQ7-F1",
    )
    if not 200 <= n_full <= 220:
        raise RuntimeError(f"PDL1_full has {n_full} residues; expected ~220")

    n_igv = extract_residue_range(
        pdb_5jds, "A", 19, 127, out_dir / "PDL1_IgV.pdb",
        header_note="IgV domain from 5JDS chain A (1.7 A experimental)",
    )
    if not 100 <= n_igv <= 109:
        raise RuntimeError(f"PDL1_IgV has {n_igv} residues; expected 100-109")

    pdl1_chain, pd1_chain = identify_complex_chains(pdb_4zqk)
    interface_4zqk = find_interface_residues(pdb_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    if not 8 <= len(interface_4zqk) <= 25:
        raise RuntimeError(f"interface_4zqk has {len(interface_4zqk)} residues; expected 8-25")

    mapping, rmsd = map_residues_via_superposition(
        pdb_4zqk, pdl1_chain, pdb_5jds, "A", interface_4zqk
    )
    if rmsd > 2.0:
        raise RuntimeError(f"4ZQK->5JDS superposition RMSD {rmsd:.2f}A; expected <2.0")
    mapped_resnums = sorted({mapping[r] for r in interface_4zqk if r in mapping})
    n_iface = extract_residues_by_number_list(
        pdb_5jds, "A", mapped_resnums,
        out_dir / "PDL1_interface.pdb",
        header_note=f"PD-1 binding face on 5JDS (from 4ZQK, cutoff 5.0A, rmsd {rmsd:.2f}A)",
    )
    if not 8 <= n_iface <= 25:
        raise RuntimeError(f"PDL1_interface has {n_iface} residues; expected 8-25")

    print(f"OK: PDL1_full ({n_full} res, AFDB), PDL1_IgV ({n_igv} res, 5JDS), PDL1_interface ({n_iface} res, 5JDS)")
    print(f"    interface residues in 5JDS numbering: {mapped_resnums}")
    print(f"    superposition RMSD (4ZQK PD-L1 vs 5JDS): {rmsd:.3f} A")


def find_interface_residues(
    src_pdb: Path, host_chain: str, partner_chain: str, cutoff: float
) -> list[int]:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    partner_atoms = list(model[partner_chain].get_atoms())
    ns = NeighborSearch(partner_atoms)
    interface = set()
    for residue in model[host_chain].get_residues():
        if residue.id[0] != " ":
            continue
        for atom in residue.get_atoms():
            if ns.search(atom.coord, cutoff, level="A"):
                interface.add(residue.id[1])
                break
    return sorted(interface)


class _ResidueRangeSelect(Select):
    def __init__(self, chain_id: str, res_start: int, res_end: int):
        self.chain_id = chain_id
        self.res_start = res_start
        self.res_end = res_end

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        if residue.id[0] != " ":
            return 0
        return self.res_start <= residue.id[1] <= self.res_end


def extract_residue_range(
    src_pdb: Path,
    chain_id: str,
    res_start: int,
    res_end: int,
    out_pdb: Path,
    header_note: str,
) -> int:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    if chain_id not in {c.id for c in model.get_chains()}:
        raise ValueError(f"Chain {chain_id} not found in {src_pdb}")

    residues = [
        r for r in model[chain_id].get_residues()
        if r.id[0] == " " and res_start <= r.id[1] <= res_end
    ]
    if not residues:
        raise RuntimeError(f"No residues in range {res_start}-{res_end} of chain {chain_id}")

    io = PDBIO()
    io.set_structure(structure)
    tmp = out_pdb.with_suffix(".tmp.pdb")
    io.save(str(tmp), _ResidueRangeSelect(chain_id, res_start, res_end))

    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    header_lines = [
        f"REMARK 999 SOURCE_PDB {src_pdb.stem}",
        f"REMARK 999 CHAIN {chain_id}",
        f"REMARK 999 RES_RANGE {res_start}-{res_end}",
        f"REMARK 999 N_RESIDUES {len(residues)}",
        f"REMARK 999 NOTE {header_note}",
        f"REMARK 999 GENERATED {timestamp}",
    ]
    _write_with_header(tmp, out_pdb, header_lines)
    tmp.unlink()
    return len(residues)


if __name__ == "__main__":
    main()
