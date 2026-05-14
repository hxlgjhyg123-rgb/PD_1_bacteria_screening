from pathlib import Path
import pytest
from prep_refs import (
    download_pdb, extract_chain, extract_residue_range,
    identify_complex_chains, find_interface_residues,
    map_residues_via_superposition, extract_residues_by_number_list,
)


@pytest.fixture(scope="module")
def shared_5jds(tmp_path_factory):
    """Download 5JDS once per test module to avoid hammering RCSB."""
    p = tmp_path_factory.mktemp("pdbs") / "5JDS.pdb"
    download_pdb("5JDS", p)
    return p


@pytest.fixture(scope="module")
def shared_4zqk(tmp_path_factory):
    p = tmp_path_factory.mktemp("pdbs") / "4ZQK.pdb"
    download_pdb("4ZQK", p)
    return p


def test_download_pdb_5jds(tmp_path):
    out = tmp_path / "5JDS.pdb"
    download_pdb("5JDS", out)
    assert out.exists()
    text = out.read_text()
    assert text.startswith("HEADER") or "ATOM" in text[:5000]
    assert len(text) > 10_000  # PD-L1 ECD is not tiny


def test_download_pdb_invalid_raises(tmp_path):
    out = tmp_path / "ZZZZ.pdb"
    with pytest.raises(Exception):
        download_pdb("ZZZZ", out)


def test_extract_chain_a_5jds(tmp_path, shared_5jds):
    out = tmp_path / "5JDS_chainA.pdb"
    n_residues = extract_chain(shared_5jds, "A", out, header_note="test")
    assert out.exists()
    assert n_residues > 100
    text = out.read_text()
    assert "REMARK 999 SOURCE_PDB 5JDS" in text


def test_extract_igv_5jds(tmp_path, shared_5jds):
    out = tmp_path / "5JDS_IgV.pdb"
    n = extract_residue_range(shared_5jds, "A", 19, 127, out, header_note="IgV domain")
    assert out.exists()
    assert 100 <= n <= 109, f"got {n} residues, expected 100-109"


def test_identify_4zqk_chains(shared_4zqk):
    pdl1_chain, pd1_chain = identify_complex_chains(shared_4zqk)
    assert pdl1_chain != pd1_chain


def test_find_interface_residues_4zqk(shared_4zqk):
    pdl1_chain, pd1_chain = identify_complex_chains(shared_4zqk)
    interface = find_interface_residues(shared_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    assert 8 <= len(interface) <= 25, f"unexpected interface size {len(interface)}"
    assert all(15 <= r <= 130 for r in interface), f"residues out of IgV: {interface}"


def test_map_residues_4zqk_to_5jds(shared_4zqk, shared_5jds):
    pdl1_chain, pd1_chain = identify_complex_chains(shared_4zqk)
    interface = find_interface_residues(shared_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    mapping, rmsd = map_residues_via_superposition(
        shared_4zqk, pdl1_chain, shared_5jds, "A", interface
    )
    assert rmsd < 2.0, f"superposition RMSD too high: {rmsd}"
    # Identity mapping for residues present in both; allow a few flexible loop
    # residues to be missing from 5JDS
    assert len(mapping) >= len(interface) - 3, (
        f"too many interface residues missing in 5JDS: mapped {len(mapping)}/{len(interface)}"
    )
    for r4zqk, r5jds in mapping.items():
        assert r4zqk == r5jds  # same UniProt entry → identity


def test_extract_interface_pdb_5jds(tmp_path, shared_4zqk, shared_5jds):
    pdl1_chain, pd1_chain = identify_complex_chains(shared_4zqk)
    interface = find_interface_residues(shared_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    mapping, _ = map_residues_via_superposition(
        shared_4zqk, pdl1_chain, shared_5jds, "A", interface
    )
    mapped_resnums = sorted({mapping[r] for r in interface})
    out = tmp_path / "5JDS_interface.pdb"
    n = extract_residues_by_number_list(shared_5jds, "A", mapped_resnums, out, header_note="interface")
    assert out.exists()
    assert n == len(mapped_resnums)
    assert 8 <= n <= 25


def test_prep_refs_main_end_to_end(tmp_path):
    from prep_refs import main
    out_dir = tmp_path / "refs"
    out_dir.mkdir(parents=True)
    main(out_dir=out_dir)
    full = out_dir / "PDL1_full.pdb"
    igv = out_dir / "PDL1_IgV.pdb"
    interface = out_dir / "PDL1_interface.pdb"
    assert full.exists() and igv.exists() and interface.exists()
    assert "REMARK 999 RES_RANGE 19-238" in full.read_text()
    assert "REMARK 999 RES_RANGE 19-127" in igv.read_text()
    assert "REMARK 999 RES_LIST" in interface.read_text()
