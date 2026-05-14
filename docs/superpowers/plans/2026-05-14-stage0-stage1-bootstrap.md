# Stage 0 + Stage 1 Bootstrap Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Bootstrap PD-1/PD-L1 bacterial mimicry screening project — set up project skeleton, generate PD-L1 reference structures, build Tier 1 ground-truth list, and run Stage 1 online prescreen via cluster.foldseek.com / search.foldseek.com to produce `candidate_pool.tsv` for Stage 2.

**Architecture:** Computational biology pipeline (not a software product). Stage 0 is a one-shot setup that produces three reference PDBs from RCSB. Stage 1 is "manual web upload + scripted parse/merge" — Foldseek's web tools have no stable API. Scripts are TDD'd with fixture-based unit tests plus one end-to-end integration test.

**Tech Stack:** Python 3.11+, Biopython (PDB I/O + Superimposer), pandas (TSV I/O), requests (UniProt/NCBI API), pytest, PyYAML. Manual: PyMOL for human inspection of reference PDBs.

**Spec reference:** [2026-05-14-stage0-stage1-bootstrap-design.md](../specs/2026-05-14-stage0-stage1-bootstrap-design.md)

---

## File Structure

**Stage 0 (produced by this plan):**
- `README.md` — project overview, how to run
- `config.yaml` — locked thresholds and schemas (per spec §3)
- `requirements.txt` — Python dependencies
- `.gitignore` — exclude raw downloads, caches, large outputs
- `data/refs/prep_refs.py` — generates three reference PDBs
- `data/refs/{5JDS_full,5JDS_IgV,5JDS_interface}.pdb` — outputs of prep_refs.py
- `data/tier1_groundtruth.tsv` — known PD-L1-related bacterial proteins
- `docs/decisions/tier1_selection.md` — literature notes for Tier 1 list

**Stage 1 scripts:**
- `scripts/stage1/parse_foldseek_result.py` — parse one raw Foldseek TSV → standardized TSV
- `scripts/stage1/merge_candidate_pool.py` — merge 4 parsed TSVs + taxonomy enrichment → `candidate_pool.tsv`
- `scripts/utils/taxonomy.py` — UniProt + NCBI Taxonomy lookup with local cache

**Tests:**
- `tests/conftest.py` — pytest fixtures
- `tests/fixtures/raw_cluster_sample.tsv`, `raw_search_sample.tsv` — mock Foldseek outputs
- `tests/test_prep_refs.py`
- `tests/test_parse_foldseek_result.py`
- `tests/test_merge_candidate_pool.py`
- `tests/test_taxonomy.py`

**Outputs:**
- `results/stage1_online/{cluster_foldseek,search_foldseek}/raw_*.tsv` — manual downloads
- `results/stage1_online/parsed/*.tsv` — parser outputs
- `results/stage1_online/candidate_pool.tsv` — merged pool (Stage 2 input)
- `data/cache/uniprot_lineage.json`, `data/cache/ncbi_phylum.json` — API caches

**Design boundaries:**
- `parse_foldseek_result.py` is pure parsing — no network, no taxonomy lookups. Stateless transform.
- `taxonomy.py` is the only network-touching module. Cached so it's deterministic after first run.
- `merge_candidate_pool.py` orchestrates merge + calls `taxonomy.py`. Doesn't know parsing details.

---

## Task 1: Project setup (env, skeleton, git)

**Files:**
- Create: `requirements.txt`, `README.md`, `config.yaml`, `.gitignore`
- Create dirs: `data/refs/`, `data/cache/`, `results/stage1_online/{cluster_foldseek,search_foldseek,parsed}/`, `scripts/stage1/`, `scripts/utils/`, `tests/fixtures/`, `docs/decisions/`

- [ ] **Step 1: Create directory structure**

Run (PowerShell):
```powershell
$dirs = @(
  "data/refs", "data/cache",
  "results/stage1_online/cluster_foldseek",
  "results/stage1_online/search_foldseek",
  "results/stage1_online/parsed",
  "scripts/stage1", "scripts/utils",
  "tests/fixtures",
  "docs/decisions"
)
foreach ($d in $dirs) { New-Item -ItemType Directory -Force -Path $d | Out-Null }
```

Expected: directories created with no errors.

- [ ] **Step 2: Write `requirements.txt`**

```
biopython==1.83
pandas==2.2.2
pyyaml==6.0.1
requests==2.32.3
pytest==8.2.2
```

- [ ] **Step 3: Write `.gitignore`**

```
__pycache__/
*.pyc
.pytest_cache/
.venv/
venv/
data/cache/*.json
results/stage1_online/cluster_foldseek/raw_*.tsv
results/stage1_online/search_foldseek/raw_*.tsv
*.pdb.gz
.vscode/
.idea/
```

Note: raw Foldseek downloads are gitignored because they're often large and re-downloadable. Parsed and merged outputs ARE tracked (they're small and load-bearing for Stage 2).

- [ ] **Step 4: Write `config.yaml` (per spec §3)**

```yaml
references:
  pdb_pdl1: "5JDS"
  pdb_complex: "4ZQK"
  igv_residues: [19, 127]
  interface_distance_A: 5.0
  pd1_key_residues: [56, 58, 113, 115, 121, 122, 123, 125]

human_homology_exclude:
  evalue_max: 1.0e-10
  identity_min_pct: 30

diversity_constraint:
  min_phyla: 5
  min_subcellular_categories: 3

stage1:
  taxonomy_filter: "Bacteria"
  keep_archaea_flagged: true
  candidate_pool_schema:
    - target_id
    - source_db
    - query_type
    - tool
    - tm_score
    - seq_identity
    - aln_length
    - organism
    - phylum
    - hit_rank
    - notes

paths:
  refs_dir: "data/refs"
  tier1_tsv: "data/tier1_groundtruth.tsv"
  cache_dir: "data/cache"
  stage1_raw_cluster: "results/stage1_online/cluster_foldseek"
  stage1_raw_search: "results/stage1_online/search_foldseek"
  stage1_parsed: "results/stage1_online/parsed"
  stage1_pool: "results/stage1_online/candidate_pool.tsv"
```

- [ ] **Step 5: Write `README.md`**

```markdown
# PD-1/PD-L1 Bacterial Mimicry Screening

Computational pipeline to identify gut bacterial proteins that structurally mimic human PD-L1 and may bind PD-1. See `CLAUDE.md` for project background and design decisions.

## Status
- [x] Stage 0: project bootstrap, reference structures, Tier 1 list
- [ ] Stage 1: online prescreen (cluster.foldseek.com + search.foldseek.com)
- [ ] Stage 2: local Foldseek three-strategy intersection + human homology filter
- [ ] Stage 3: complex prediction (Foldseek-Multimer + Boltz-2/Chai-1 + AF3)
- [ ] Stage 4: scoring + diversity-constrained final 10 candidates

## Setup
```bash
python -m venv .venv
.venv\Scripts\activate  # Windows
pip install -r requirements.txt
```

## Stage 0: bootstrap
```bash
python data/refs/prep_refs.py
pytest tests/ -v
```

## Stage 1: online prescreen
See `docs/superpowers/specs/2026-05-14-stage0-stage1-bootstrap-design.md` §6.

## Docs
- Design specs: `docs/superpowers/specs/`
- Implementation plans: `docs/superpowers/plans/`
- Per-decision notes: `docs/decisions/`
```

- [ ] **Step 6: Install dependencies and verify**

Run:
```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python -c "import Bio, pandas, yaml, requests, pytest; print('ok')"
```

Expected: `ok`

- [ ] **Step 7: Initialize git and make first commit**

```powershell
git init
git add CLAUDE.md README.md config.yaml requirements.txt .gitignore docs/superpowers/
git commit -m "chore: bootstrap project skeleton, config.yaml, deps"
```

Expected: commit succeeds. If git is not installed or user prefers no git, skip this step and skip the `git add` / `git commit` steps in all later tasks.

---

## Task 2: Tier 1 ground-truth list

**Files:**
- Create: `data/tier1_groundtruth.tsv`
- Create: `docs/decisions/tier1_selection.md`

**Goal:** Build a small validation set of known/published PD-L1-related bacterial proteins. Used in Stage 1 success check (must rediscover at least Amuc_1100). NOT part of the final 10 candidates.

- [ ] **Step 1: Literature scan**

Search PubMed and Google Scholar for the following queries:
- `"Akkermansia muciniphila" AND ("PD-L1" OR "PD-1" OR "checkpoint")`
- `"bacterial" AND "PD-L1" AND ("mimicry" OR "homolog")`
- `"gut microbiome" AND "PD-1" AND "structural"`
- Authors to track: Routy B, Sivan A, Vétizou M (immune checkpoint × microbiome)

Take notes in `docs/decisions/tier1_selection.md` as you go. Include: citation (DOI/PMID), claimed mechanism, UniProt ID if mentioned, organism.

- [ ] **Step 2: Write `docs/decisions/tier1_selection.md`**

Template (fill with real findings):

```markdown
# Tier 1 ground-truth selection — 2026-05-14

## Inclusion criteria (per spec §5.3)
- Bacterial or archaeal protein
- Published evidence of PD-L1 structural similarity, PD-1 modulation, or gut immune-checkpoint relevance
- UniProt entry exists with retrievable structure (AFDB-predicted is fine)

## Selected candidates

### Amuc_1100 — Akkermansia muciniphila
- UniProt: B2UR41
- Organism: Akkermansia muciniphila ATCC BAA-835
- Phylum: Verrucomicrobiota
- Evidence: outer membrane protein; immune-modulatory in mice (Plovier et al. Nat Med 2017, PMID 27892954); linked to anti-PD-1 efficacy (Routy et al. Science 2018, PMID 29097494)
- Evidence type: immunomodulatory + clinical correlation (not direct structural mimicry yet — that's what we're testing)
- Expected in Stage 1: uncertain. Amuc_1100 has its own AFDB entry. If Foldseek finds it as a 5JDS structural hit, that's a strong positive signal. If not, Amuc_1100 may not be a structural mimic — and the project might still find better candidates.

### [add 4-6 more from literature scan]
- ...
```

- [ ] **Step 3: Write `data/tier1_groundtruth.tsv`**

Columns: `uniprot_id\torganism\tphylum\tsource_citation\tevidence_type\texpected_in_stage1`

Example row:
```
B2UR41	Akkermansia muciniphila ATCC BAA-835	Verrucomicrobiota	PMID:29097494	immunomodulatory	uncertain
```

Save with UTF-8 encoding, no BOM, tab-separated. Verify by running:
```powershell
python -c "import pandas as pd; df = pd.read_csv('data/tier1_groundtruth.tsv', sep='\t'); print(df); assert 'B2UR41' in df['uniprot_id'].values"
```

Expected: prints dataframe with at least Amuc_1100 row; assertion passes.

- [ ] **Step 4: Commit**

```powershell
git add data/tier1_groundtruth.tsv docs/decisions/tier1_selection.md
git commit -m "feat(stage0): add Tier 1 ground-truth list seeded with Amuc_1100"
```

---

## Task 3: `prep_refs.py` — PDB download helper

**Files:**
- Create: `data/refs/prep_refs.py`
- Create: `tests/test_prep_refs.py`
- Create: `tests/conftest.py`

- [ ] **Step 1: Write failing test for `download_pdb`**

`tests/conftest.py`:
```python
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "data" / "refs"))
```

`tests/test_prep_refs.py`:
```python
from pathlib import Path
import pytest
from prep_refs import download_pdb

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
```

- [ ] **Step 2: Run test, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_download_pdb_5jds -v
```

Expected: `ModuleNotFoundError: No module named 'prep_refs'` or similar.

- [ ] **Step 3: Implement `download_pdb` in `data/refs/prep_refs.py`**

```python
"""Generate PD-L1 reference structures for Stage 0.

Outputs three PDB files in this directory:
  - 5JDS_full.pdb       : 5JDS chain A (full PD-L1 ECD)
  - 5JDS_IgV.pdb        : 5JDS chain A residues 19-127 (IgV domain)
  - 5JDS_interface.pdb  : 5JDS residues at the PD-1 binding face (extracted via 4ZQK)

See spec §4 for design rationale.
"""
from __future__ import annotations
import sys
from pathlib import Path
from datetime import datetime

import requests

RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"


def download_pdb(pdb_id: str, out_path: Path) -> None:
    pdb_id = pdb_id.upper()
    url = RCSB_URL.format(pdb_id=pdb_id)
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    if "ATOM" not in r.text[:5000] and "HETATM" not in r.text[:5000]:
        raise RuntimeError(f"Downloaded file for {pdb_id} does not look like a PDB")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(r.text)
```

- [ ] **Step 4: Run test, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_download_pdb_5jds tests/test_prep_refs.py::test_download_pdb_invalid_raises -v
```

Expected: both PASS. (Note: requires network. If offline, mark `xfail` with reason — but do not skip permanently.)

- [ ] **Step 5: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py tests/conftest.py
git commit -m "feat(stage0): add prep_refs.download_pdb with RCSB fetch + validation"
```

---

## Task 4: `prep_refs.py` — extract chain A full

**Files:**
- Modify: `data/refs/prep_refs.py`
- Modify: `tests/test_prep_refs.py`

- [ ] **Step 1: Write failing test for `extract_chain`**

Append to `tests/test_prep_refs.py`:
```python
from prep_refs import extract_chain

def test_extract_chain_a_5jds(tmp_path):
    full_5jds = tmp_path / "5JDS.pdb"
    from prep_refs import download_pdb
    download_pdb("5JDS", full_5jds)
    out = tmp_path / "5JDS_chainA.pdb"
    n_residues = extract_chain(full_5jds, "A", out, header_note="test")
    assert out.exists()
    assert n_residues > 100  # PD-L1 ECD is ~210 residues
    text = out.read_text()
    assert "REMARK 999 SOURCE_PDB 5JDS" in text or "REMARK 999" in text  # provenance written
```

- [ ] **Step 2: Run test, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_extract_chain_a_5jds -v
```

Expected: `ImportError: cannot import name 'extract_chain'`.

- [ ] **Step 3: Implement `extract_chain`**

Append to `data/refs/prep_refs.py`:
```python
from Bio.PDB import PDBParser, PDBIO, Select


class _ChainSelect(Select):
    def __init__(self, chain_id: str):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        # Skip water and non-standard residues without backbone N/CA/C/O
        if residue.id[0] != " ":  # hetero flag (waters, ligands)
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

    timestamp = datetime.utcnow().isoformat(timespec="seconds") + "Z"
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
```

- [ ] **Step 4: Run test, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_extract_chain_a_5jds -v
```

Expected: PASS.

- [ ] **Step 5: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py
git commit -m "feat(stage0): add prep_refs.extract_chain with provenance header"
```

---

## Task 5: `prep_refs.py` — extract IgV domain (residues 19-127)

**Files:**
- Modify: `data/refs/prep_refs.py`
- Modify: `tests/test_prep_refs.py`

- [ ] **Step 1: Write failing test for `extract_residue_range`**

Append to `tests/test_prep_refs.py`:
```python
from prep_refs import extract_residue_range

def test_extract_igv_5jds(tmp_path):
    src = tmp_path / "5JDS.pdb"
    from prep_refs import download_pdb
    download_pdb("5JDS", src)
    out = tmp_path / "5JDS_IgV.pdb"
    n = extract_residue_range(src, "A", 19, 127, out, header_note="IgV domain")
    assert out.exists()
    # IgV residues 19-127 inclusive = 109 residues if all present
    # 5JDS may have gaps; accept 100-109 as healthy
    assert 100 <= n <= 109, f"got {n} residues, expected 100-109"
```

- [ ] **Step 2: Run test, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_extract_igv_5jds -v
```

Expected: `ImportError`.

- [ ] **Step 3: Implement `extract_residue_range`**

Append to `data/refs/prep_refs.py`:
```python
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
        resnum = residue.id[1]
        return self.res_start <= resnum <= self.res_end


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

    timestamp = datetime.utcnow().isoformat(timespec="seconds") + "Z"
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
```

- [ ] **Step 4: Run test, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_extract_igv_5jds -v
```

Expected: PASS.

- [ ] **Step 5: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py
git commit -m "feat(stage0): add extract_residue_range, validated on 5JDS IgV 19-127"
```

---

## Task 6: `prep_refs.py` — identify 4ZQK chains and interface residues

**Files:**
- Modify: `data/refs/prep_refs.py`
- Modify: `tests/test_prep_refs.py`

**Context:** 4ZQK contains both PD-L1 (longer chain, ~220 residues) and PD-1 (shorter, ~120 residues). They are NOT consistently labeled across PDB versions — we identify by length. Then for each PD-L1 residue, check whether any of its atoms sit within `interface_distance_A` (5.0 Å) of any PD-1 atom.

- [ ] **Step 1: Write failing test**

Append to `tests/test_prep_refs.py`:
```python
from prep_refs import identify_complex_chains, find_interface_residues

def test_identify_4zqk_chains(tmp_path):
    src = tmp_path / "4ZQK.pdb"
    from prep_refs import download_pdb
    download_pdb("4ZQK", src)
    pdl1_chain, pd1_chain = identify_complex_chains(src)
    assert pdl1_chain != pd1_chain
    assert pdl1_chain in {"A", "B"}
    assert pd1_chain in {"A", "B"}

def test_find_interface_residues_4zqk(tmp_path):
    src = tmp_path / "4ZQK.pdb"
    from prep_refs import download_pdb
    download_pdb("4ZQK", src)
    pdl1_chain, pd1_chain = identify_complex_chains(src)
    interface = find_interface_residues(src, pdl1_chain, pd1_chain, cutoff=5.0)
    # Published PD-L1 interface is ~12-15 residues
    assert 8 <= len(interface) <= 20, f"unexpected interface size {len(interface)}"
    # Sanity: residues should be in the IgV range of PD-L1
    assert all(15 <= r <= 130 for r in interface), f"residues out of IgV: {interface}"
```

- [ ] **Step 2: Run test, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_identify_4zqk_chains -v
```

Expected: `ImportError`.

- [ ] **Step 3: Implement chain identification and interface detection**

Append to `data/refs/prep_refs.py`:
```python
from Bio.PDB.NeighborSearch import NeighborSearch


def _count_standard_residues(chain) -> int:
    return sum(1 for r in chain.get_residues() if r.id[0] == " ")


def identify_complex_chains(src_pdb: Path) -> tuple[str, str]:
    """Return (pdl1_chain_id, pd1_chain_id). PD-L1 ECD is the longer chain."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    chains = [(c.id, _count_standard_residues(c)) for c in model.get_chains()]
    chains = [c for c in chains if c[1] >= 100]
    if len(chains) < 2:
        raise RuntimeError(f"Expected 2+ protein chains in {src_pdb}, got {chains}")
    chains.sort(key=lambda x: -x[1])
    pdl1 = chains[0][0]
    pd1 = chains[1][0]
    if not (180 <= chains[0][1] <= 240):
        raise RuntimeError(f"PD-L1 chain length {chains[0][1]} out of expected range 180-240")
    if not (100 <= chains[1][1] <= 160):
        raise RuntimeError(f"PD-1 chain length {chains[1][1]} out of expected range 100-160")
    return pdl1, pd1


def find_interface_residues(
    src_pdb: Path, host_chain: str, partner_chain: str, cutoff: float
) -> list[int]:
    """Return sorted list of `host_chain` residue numbers with any atom within
    `cutoff` Angstroms of any atom in `partner_chain`."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(src_pdb))
    model = next(structure.get_models())
    partner_atoms = [a for a in model[partner_chain].get_atoms()]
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
```

- [ ] **Step 4: Run tests, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_identify_4zqk_chains tests/test_prep_refs.py::test_find_interface_residues_4zqk -v
```

Expected: both PASS.

- [ ] **Step 5: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py
git commit -m "feat(stage0): identify 4ZQK chains by length, extract 5A interface residues"
```

---

## Task 7: `prep_refs.py` — superimpose 4ZQK onto 5JDS and write `5JDS_interface.pdb`

**Files:**
- Modify: `data/refs/prep_refs.py`
- Modify: `tests/test_prep_refs.py`

**Context:** 5JDS and 4ZQK both contain human PD-L1, so residue numbering should match for the IgV domain. We verify by aligning Cα atoms and checking RMSD is small (<2 Å). Then we extract the interface residues directly from 5JDS using their numbers.

- [ ] **Step 1: Write failing test**

Append to `tests/test_prep_refs.py`:
```python
from prep_refs import map_residues_via_superposition, extract_residues_by_number_list

def test_map_residues_4zqk_to_5jds(tmp_path):
    from prep_refs import download_pdb, identify_complex_chains, find_interface_residues
    src_4zqk = tmp_path / "4ZQK.pdb"
    src_5jds = tmp_path / "5JDS.pdb"
    download_pdb("4ZQK", src_4zqk)
    download_pdb("5JDS", src_5jds)
    pdl1_chain, pd1_chain = identify_complex_chains(src_4zqk)
    interface_4zqk = find_interface_residues(src_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    mapping, rmsd = map_residues_via_superposition(
        src_4zqk, pdl1_chain, src_5jds, "A", interface_4zqk
    )
    assert rmsd < 2.0, f"superposition RMSD too high: {rmsd}"
    # For same protein different crystal, residue numbers usually match
    for r4zqk in interface_4zqk:
        assert r4zqk in mapping
        # 99% of the time mapping is identity; flag if not
    n_identity = sum(1 for r in interface_4zqk if mapping[r] == r)
    assert n_identity >= len(interface_4zqk) - 2

def test_extract_interface_pdb_5jds(tmp_path):
    from prep_refs import download_pdb, identify_complex_chains, find_interface_residues
    src_4zqk = tmp_path / "4ZQK.pdb"
    src_5jds = tmp_path / "5JDS.pdb"
    download_pdb("4ZQK", src_4zqk)
    download_pdb("5JDS", src_5jds)
    pdl1_chain, pd1_chain = identify_complex_chains(src_4zqk)
    interface_4zqk = find_interface_residues(src_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    mapping, _ = map_residues_via_superposition(
        src_4zqk, pdl1_chain, src_5jds, "A", interface_4zqk
    )
    mapped_resnums = sorted({mapping[r] for r in interface_4zqk})
    out = tmp_path / "5JDS_interface.pdb"
    n = extract_residues_by_number_list(src_5jds, "A", mapped_resnums, out, header_note="interface")
    assert out.exists()
    assert n == len(mapped_resnums)
    assert 8 <= n <= 20
```

- [ ] **Step 2: Run tests, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_map_residues_4zqk_to_5jds -v
```

Expected: `ImportError`.

- [ ] **Step 3: Implement superposition and residue extraction by list**

Append to `data/refs/prep_refs.py`:
```python
from Bio.PDB.Superimposer import Superimposer


def _ca_atoms_by_resnum(chain) -> dict[int, "Atom"]:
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
    """Superimpose chain_a onto chain_b using shared Cα residues, then for each
    residue in residues_a find the closest Cα residue in chain_b (within 1.5 A).
    Returns (mapping_a_to_b, rmsd)."""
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
    fixed = [ca_b[r] for r in shared]
    moving = [ca_a[r] for r in shared]
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    sup.apply(sa.get_atoms())
    rmsd = float(sup.rms)

    # Reload Cα coords for chain_a (now superposed)
    ca_a_after = _ca_atoms_by_resnum(chain_a_obj)
    mapping: dict[int, int] = {}
    for r in residues_a:
        if r not in ca_a_after:
            raise RuntimeError(f"Residue {r} missing Cα in {src_a_pdb}")
        target_coord = ca_a_after[r].coord
        best_r, best_d = None, 1e9
        for rb, atom_b in ca_b.items():
            d = float(((atom_b.coord - target_coord) ** 2).sum() ** 0.5)
            if d < best_d:
                best_d, best_r = d, rb
        if best_d > 1.5:
            raise RuntimeError(f"No close Cα in target for residue {r} (best d={best_d:.2f}A)")
        mapping[r] = best_r
    return mapping, rmsd


class _ResidueListSelect(Select):
    def __init__(self, chain_id: str, residue_numbers: set[int]):
        self.chain_id = chain_id
        self.residue_numbers = residue_numbers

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
    io.save(str(tmp), _ResidueListSelect(chain_id, set(residue_numbers)))

    timestamp = datetime.utcnow().isoformat(timespec="seconds") + "Z"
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
```

- [ ] **Step 4: Run tests, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_map_residues_4zqk_to_5jds tests/test_prep_refs.py::test_extract_interface_pdb_5jds -v
```

Expected: both PASS.

- [ ] **Step 5: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py
git commit -m "feat(stage0): superimpose 4ZQK onto 5JDS, extract interface PDB"
```

---

## Task 8: `prep_refs.py` — main entrypoint + end-to-end integration test

**Files:**
- Modify: `data/refs/prep_refs.py`
- Modify: `tests/test_prep_refs.py`

- [ ] **Step 1: Write failing integration test**

Append to `tests/test_prep_refs.py`:
```python
def test_prep_refs_main_end_to_end(tmp_path, monkeypatch):
    """Run prep_refs end-to-end. Writes to a temp refs dir."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "data" / "refs").mkdir(parents=True)
    from prep_refs import main
    out_dir = tmp_path / "data" / "refs"
    main(out_dir=out_dir)
    full = out_dir / "5JDS_full.pdb"
    igv = out_dir / "5JDS_IgV.pdb"
    interface = out_dir / "5JDS_interface.pdb"
    assert full.exists() and igv.exists() and interface.exists()
    assert "REMARK 999" in full.read_text()
    assert "REMARK 999 RES_RANGE 19-127" in igv.read_text()
    assert "REMARK 999 RES_LIST" in interface.read_text()
```

- [ ] **Step 2: Run, verify FAIL**

```powershell
pytest tests/test_prep_refs.py::test_prep_refs_main_end_to_end -v
```

Expected: `ImportError: cannot import name 'main'`.

- [ ] **Step 3: Implement `main`**

Append to `data/refs/prep_refs.py`:
```python
def main(out_dir: Path = Path("data/refs")) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tmpdir = out_dir / ".tmp"
    tmpdir.mkdir(exist_ok=True)

    pdb_5jds = tmpdir / "5JDS.pdb"
    pdb_4zqk = tmpdir / "4ZQK.pdb"
    download_pdb("5JDS", pdb_5jds)
    download_pdb("4ZQK", pdb_4zqk)

    # 5JDS_full
    n_full = extract_chain(pdb_5jds, "A", out_dir / "5JDS_full.pdb", header_note="full PD-L1 ECD")
    if n_full < 100:
        raise RuntimeError(f"5JDS_full has only {n_full} residues; expected >100")

    # 5JDS_IgV (residues 19-127)
    n_igv = extract_residue_range(
        pdb_5jds, "A", 19, 127, out_dir / "5JDS_IgV.pdb", header_note="IgV domain"
    )
    if not 100 <= n_igv <= 109:
        raise RuntimeError(f"5JDS_IgV has {n_igv} residues; expected 100-109")

    # Interface: extract from 4ZQK, map to 5JDS, save
    pdl1_chain, pd1_chain = identify_complex_chains(pdb_4zqk)
    interface_4zqk = find_interface_residues(pdb_4zqk, pdl1_chain, pd1_chain, cutoff=5.0)
    if not 8 <= len(interface_4zqk) <= 20:
        raise RuntimeError(f"interface_4zqk has {len(interface_4zqk)} residues; expected 8-20")

    mapping, rmsd = map_residues_via_superposition(
        pdb_4zqk, pdl1_chain, pdb_5jds, "A", interface_4zqk
    )
    if rmsd > 2.0:
        raise RuntimeError(f"4ZQK->5JDS superposition RMSD {rmsd:.2f}A; expected <2.0")
    mapped_resnums = sorted({mapping[r] for r in interface_4zqk})
    n_iface = extract_residues_by_number_list(
        pdb_5jds, "A", mapped_resnums,
        out_dir / "5JDS_interface.pdb",
        header_note=f"PD-1 binding face (from 4ZQK, cutoff 5.0A, rmsd {rmsd:.2f}A)"
    )
    if not 8 <= n_iface <= 20:
        raise RuntimeError(f"5JDS_interface has {n_iface} residues; expected 8-20")

    print(f"OK: 5JDS_full ({n_full} res), 5JDS_IgV ({n_igv} res), 5JDS_interface ({n_iface} res)")
    print(f"    interface residues in 5JDS numbering: {mapped_resnums}")
    print(f"    superposition RMSD: {rmsd:.3f} A")


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run integration test, verify PASS**

```powershell
pytest tests/test_prep_refs.py::test_prep_refs_main_end_to_end -v
```

Expected: PASS.

- [ ] **Step 5: Run prep_refs.py for real (writes to `data/refs/`)**

```powershell
python data/refs/prep_refs.py
```

Expected:
- prints residue counts and interface residue list
- creates `data/refs/5JDS_full.pdb`, `5JDS_IgV.pdb`, `5JDS_interface.pdb`
- creates `data/refs/.tmp/{5JDS,4ZQK}.pdb` (these are gitignored)

Verify each PDB:
```powershell
Get-Content data/refs/5JDS_full.pdb -TotalCount 10
Get-Content data/refs/5JDS_IgV.pdb -TotalCount 10
Get-Content data/refs/5JDS_interface.pdb -TotalCount 10
```

Each should show `REMARK 999` lines describing source PDB, chain, residues.

- [ ] **Step 6: Update .gitignore for prep_refs temp dir**

Add to `.gitignore`:
```
data/refs/.tmp/
```

- [ ] **Step 7: Commit**

```powershell
git add data/refs/prep_refs.py tests/test_prep_refs.py .gitignore
git add data/refs/5JDS_full.pdb data/refs/5JDS_IgV.pdb data/refs/5JDS_interface.pdb
git commit -m "feat(stage0): prep_refs main entrypoint, three reference PDBs generated"
```

---

## **HUMAN CHECKPOINT A — PyMOL visual inspection of three PDB files**

Before proceeding to Stage 1 scripts, the user must visually inspect the three PDB files in PyMOL or similar viewer to confirm:

- `5JDS_full.pdb` looks like the full PD-L1 ECD (β-sandwich Ig fold visible)
- `5JDS_IgV.pdb` is the membrane-distal IgV domain (residues 19-127), not the IgC or other
- `5JDS_interface.pdb` residues all sit on the surface facing where PD-1 would bind (not buried, not on the wrong face)

If any of these fail visual inspection, debug `prep_refs.py` — DO NOT proceed.

After passing inspection, the user signals approval to proceed to Task 9.

---

## Task 9: `parse_foldseek_result.py` — standardize one raw Foldseek TSV

**Files:**
- Create: `scripts/stage1/parse_foldseek_result.py`
- Create: `tests/test_parse_foldseek_result.py`
- Create: `tests/fixtures/raw_cluster_sample.tsv`
- Create: `tests/fixtures/raw_search_sample.tsv`

**Context:** cluster.foldseek.com and search.foldseek.com return slightly different TSV column orderings. The parser:
1. Reads the header line
2. Maps known column aliases to a canonical schema
3. Outputs `target_id, raw_tm_score, seq_identity, aln_length, organism, source_db`
4. Fails loud on unrecognized columns

Real column names (as of 2026 versions of the tools) typically include:
- `target` or `tname` → target_id
- `tmscore` or `alntmscore` or `tmalign_tmscore` → raw_tm_score
- `fident` or `pident` → seq_identity
- `alnlen` → aln_length
- `taxname` or `organism` → organism

If a column is missing, output NaN for that field — don't fail. If schema is fundamentally wrong (no `target` column), fail loud.

- [ ] **Step 1: Create fixture files**

`tests/fixtures/raw_cluster_sample.tsv`:
```
query	target	tmscore	fident	alnlen	taxname
5JDS_A	AF-Q9NZQ7-F1	1.000	100.0	220	Homo sapiens
5JDS_A	AF-B2UR41-F1	0.512	18.3	185	Akkermansia muciniphila ATCC BAA-835
5JDS_A	AF-A0A1B2C3D4-F1	0.487	15.1	168	Bacteroides fragilis
5JDS_A	MGYP123456789	0.473	14.0	172	uncultured Firmicutes bacterium
```

`tests/fixtures/raw_search_sample.tsv`:
```
query	tname	alntmscore	pident	alnlen	organism
5JDS_A	AF-B2UR41-F1	0.518	19.0	186	Akkermansia muciniphila
5JDS_A	AF-Q1Q1Q1-F1	0.499	17.2	175	Faecalibacterium prausnitzii
5JDS_A	AF-K3K3K3-F1	0.466	13.4	160	Methanobrevibacter smithii
```

- [ ] **Step 2: Write failing tests**

`tests/test_parse_foldseek_result.py`:
```python
from pathlib import Path
import pandas as pd
import pytest

from scripts.stage1.parse_foldseek_result import parse, infer_source_db

FIX = Path(__file__).parent / "fixtures"

def test_parse_cluster_sample(tmp_path):
    out = tmp_path / "parsed.tsv"
    df = parse(FIX / "raw_cluster_sample.tsv", out)
    assert list(df.columns) == [
        "target_id", "raw_tm_score", "seq_identity", "aln_length", "organism", "source_db", "hit_rank"
    ]
    assert len(df) == 4
    assert df.iloc[1]["target_id"] == "AF-B2UR41-F1"
    assert df.iloc[1]["organism"].startswith("Akkermansia")
    assert df.iloc[1]["source_db"] == "AFDB"
    assert df.iloc[3]["source_db"] == "MGnify"
    assert out.exists()

def test_parse_search_sample(tmp_path):
    out = tmp_path / "parsed.tsv"
    df = parse(FIX / "raw_search_sample.tsv", out)
    assert df.iloc[0]["target_id"] == "AF-B2UR41-F1"
    assert df.iloc[0]["raw_tm_score"] == pytest.approx(0.518)
    assert df.iloc[0]["source_db"] == "AFDB"

def test_parse_rejects_missing_target_column(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("query\ttmscore\n5JDS_A\t0.5\n")
    with pytest.raises(ValueError, match="target"):
        parse(bad, tmp_path / "out.tsv")

def test_infer_source_db():
    assert infer_source_db("AF-Q9NZQ7-F1") == "AFDB"
    assert infer_source_db("MGYP123456789") == "MGnify"
    assert infer_source_db("Q9NZQ7") == "UniProt"
    assert infer_source_db("xyz_random") == "Unknown"
```

- [ ] **Step 3: Run, verify FAIL**

```powershell
pytest tests/test_parse_foldseek_result.py -v
```

Expected: `ModuleNotFoundError`.

- [ ] **Step 4: Implement parser**

`scripts/stage1/parse_foldseek_result.py`:
```python
"""Parse one raw Foldseek web tool TSV into a standardized schema.

Standardized columns: target_id, raw_tm_score, seq_identity, aln_length, organism, source_db, hit_rank
"""
from __future__ import annotations
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

# Map source column aliases -> canonical name. First match wins.
COLUMN_ALIASES = {
    "target_id": ["target", "tname", "target_id", "subject"],
    "raw_tm_score": ["alntmscore", "tmscore", "tmalign_tmscore", "qtmscore", "ttmscore"],
    "seq_identity": ["fident", "pident", "seq_identity"],
    "aln_length": ["alnlen", "aln_length", "length"],
    "organism": ["taxname", "organism", "taxonname"],
}


def _find_col(canonical: str, header: list[str]) -> str | None:
    for alias in COLUMN_ALIASES[canonical]:
        if alias in header:
            return alias
    return None


def infer_source_db(target_id: str) -> str:
    if re.match(r"^AF-[A-Z0-9]+-F\d+", target_id):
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
    print(f"Parsed {len(df)} hits → {args.output_tsv}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 5: Make `scripts/` importable**

Create empty `scripts/__init__.py` and `scripts/stage1/__init__.py`:
```powershell
New-Item -ItemType File -Force scripts/__init__.py | Out-Null
New-Item -ItemType File -Force scripts/stage1/__init__.py | Out-Null
```

- [ ] **Step 6: Run tests, verify PASS**

```powershell
pytest tests/test_parse_foldseek_result.py -v
```

Expected: 4 PASS.

- [ ] **Step 7: Commit**

```powershell
git add scripts/stage1/parse_foldseek_result.py scripts/__init__.py scripts/stage1/__init__.py
git add tests/test_parse_foldseek_result.py tests/fixtures/raw_cluster_sample.tsv tests/fixtures/raw_search_sample.tsv
git commit -m "feat(stage1): parse_foldseek_result with schema validation and source_db inference"
```

---

## Task 10: `taxonomy.py` — UniProt + NCBI lookup with local cache

**Files:**
- Create: `scripts/utils/taxonomy.py`
- Create: `scripts/utils/__init__.py`
- Create: `tests/test_taxonomy.py`

**Context:** Given a list of UniProt accession IDs or organism names, return `{accession: (organism, phylum)}`. Both lookups are cached as JSON. Phylum comes from NCBI Taxonomy `efetch`.

- [ ] **Step 1: Write failing tests**

`tests/test_taxonomy.py`:
```python
from pathlib import Path
import json
import pytest

from scripts.utils.taxonomy import (
    accession_from_afdb_id,
    fetch_uniprot_lineage,
    phylum_from_lineage_taxids,
    enrich_organism_phylum,
)

def test_accession_from_afdb_id():
    assert accession_from_afdb_id("AF-Q9NZQ7-F1-model_v4") == "Q9NZQ7"
    assert accession_from_afdb_id("AF-B2UR41-F1") == "B2UR41"
    assert accession_from_afdb_id("Q9NZQ7") == "Q9NZQ7"
    assert accession_from_afdb_id("MGYP123") is None

def test_phylum_from_lineage_taxids_offline():
    # Synthetic lineage where phylum is tagged manually
    lineage = [
        {"taxonId": 131567, "scientificName": "cellular organisms"},
        {"taxonId": 2, "scientificName": "Bacteria"},
        {"taxonId": 74201, "scientificName": "Verrucomicrobiota"},  # phylum
        {"taxonId": 203494, "scientificName": "Verrucomicrobiia"},
    ]
    # Without rank info we use the heuristic: entry right after "Bacteria"/"Archaea"
    assert phylum_from_lineage_taxids(lineage) == "Verrucomicrobiota"

@pytest.mark.network
def test_fetch_uniprot_lineage_amuc1100(tmp_path):
    cache = tmp_path / "uniprot.json"
    result = fetch_uniprot_lineage("B2UR41", cache_file=cache)
    assert "lineage" in result
    assert any("Verrucomicrob" in t.get("scientificName", "") for t in result["lineage"])
    # Cache should now contain the entry
    assert "B2UR41" in json.loads(cache.read_text())

def test_enrich_uses_cache(tmp_path, monkeypatch):
    cache = tmp_path / "uniprot.json"
    cache.write_text(json.dumps({
        "B2UR41": {
            "organism": "Akkermansia muciniphila",
            "lineage": [
                {"scientificName": "cellular organisms"},
                {"scientificName": "Bacteria"},
                {"scientificName": "Verrucomicrobiota"},
            ],
        }
    }))
    # Force network failure if called
    def fake_get(*args, **kwargs):
        raise AssertionError("network should not be called when cache is hot")
    monkeypatch.setattr("requests.get", fake_get)

    out = enrich_organism_phylum(["AF-B2UR41-F1"], cache_file=cache)
    assert out["AF-B2UR41-F1"]["organism"] == "Akkermansia muciniphila"
    assert out["AF-B2UR41-F1"]["phylum"] == "Verrucomicrobiota"
```

Add to `pytest.ini` or `pyproject.toml` (create `pytest.ini` at repo root):
```ini
[pytest]
markers =
    network: marks tests as requiring internet (run with -m network)
```

- [ ] **Step 2: Run, verify FAIL**

```powershell
pytest tests/test_taxonomy.py -v -m "not network"
```

Expected: `ModuleNotFoundError`.

- [ ] **Step 3: Implement `taxonomy.py`**

`scripts/utils/taxonomy.py`:
```python
"""UniProt + NCBI taxonomy lookups with local JSON caching.

Public API:
  - accession_from_afdb_id(target_id): "AF-Q9NZQ7-F1" -> "Q9NZQ7"
  - fetch_uniprot_lineage(accession, cache_file): single-accession lookup
  - phylum_from_lineage_taxids(lineage): infer phylum from a lineage list
  - enrich_organism_phylum(target_ids, cache_file): batch-enrich

Cache schema:
  {accession: {"organism": str, "lineage": [{"scientificName": str, "taxonId": int}, ...]}}
"""
from __future__ import annotations
import json
import re
import time
from pathlib import Path

import requests

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{acc}.json"

AFDB_ID_RX = re.compile(r"^AF-([A-Z0-9]+)-F\d+")
UNIPROT_ID_RX = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]"
    r"|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


def accession_from_afdb_id(target_id: str) -> str | None:
    m = AFDB_ID_RX.match(target_id)
    if m:
        return m.group(1)
    if UNIPROT_ID_RX.match(target_id):
        return target_id
    return None


def _load_cache(path: Path) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    return {}


def _save_cache(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True))


def fetch_uniprot_lineage(accession: str, cache_file: Path) -> dict:
    cache = _load_cache(cache_file)
    if accession in cache:
        return cache[accession]
    r = requests.get(UNIPROT_URL.format(acc=accession), timeout=30)
    if r.status_code == 404:
        cache[accession] = {"organism": None, "lineage": [], "missing": True}
        _save_cache(cache_file, cache)
        return cache[accession]
    r.raise_for_status()
    data = r.json()
    org = data.get("organism") or {}
    result = {
        "organism": org.get("scientificName"),
        "lineage": [
            {"scientificName": t.get("scientificName"), "taxonId": t.get("taxonId")}
            for t in (org.get("lineage") or [])
        ],
    }
    cache[accession] = result
    _save_cache(cache_file, cache)
    time.sleep(0.2)  # be polite to UniProt
    return result


# Heuristic: phylum is the taxon directly after "Bacteria" or "Archaea" in the lineage.
# UniProt lineages are already in taxonomic order from root to species.
def phylum_from_lineage_taxids(lineage: list[dict]) -> str | None:
    names = [t.get("scientificName") for t in lineage]
    for i, name in enumerate(names):
        if name in ("Bacteria", "Archaea") and i + 1 < len(names):
            return names[i + 1]
    return None


def enrich_organism_phylum(target_ids: list[str], cache_file: Path) -> dict[str, dict]:
    """Returns {target_id: {"organism": str|None, "phylum": str|None, "accession": str|None}}.

    Targets without a resolvable UniProt accession (e.g. MGnify IDs) get
    `accession=None` and require Stage 2's local pipeline to resolve.
    """
    out: dict[str, dict] = {}
    for tid in target_ids:
        acc = accession_from_afdb_id(tid)
        if acc is None:
            out[tid] = {"organism": None, "phylum": None, "accession": None}
            continue
        info = fetch_uniprot_lineage(acc, cache_file)
        out[tid] = {
            "organism": info.get("organism"),
            "phylum": phylum_from_lineage_taxids(info.get("lineage", [])),
            "accession": acc,
        }
    return out
```

- [ ] **Step 4: Run unit tests (no network), verify PASS**

```powershell
pytest tests/test_taxonomy.py -v -m "not network"
```

Expected: 3 PASS (skipping `test_fetch_uniprot_lineage_amuc1100`).

- [ ] **Step 5: Run network test once to confirm UniProt API works**

```powershell
pytest tests/test_taxonomy.py::test_fetch_uniprot_lineage_amuc1100 -v -m network
```

Expected: PASS. If it fails because the lineage doesn't contain "Verrucomicrob*" anymore (NCBI sometimes renames phyla), open `data/cache/uniprot_lineage.json` after the test and read what UniProt actually returned for B2UR41. Update the assertion if needed.

- [ ] **Step 6: Commit**

```powershell
git add scripts/utils/taxonomy.py scripts/utils/__init__.py tests/test_taxonomy.py pytest.ini
git commit -m "feat(stage1): taxonomy.py UniProt + phylum lookup with JSON cache"
```

---

## Task 11: `merge_candidate_pool.py` — merge 4 parsed TSVs into `candidate_pool.tsv`

**Files:**
- Create: `scripts/stage1/merge_candidate_pool.py`
- Create: `tests/test_merge_candidate_pool.py`
- Create: `tests/fixtures/parsed_*.tsv` (4 files)

- [ ] **Step 1: Create fixture parsed TSVs**

`tests/fixtures/parsed_cluster_full.tsv`:
```
target_id	raw_tm_score	seq_identity	aln_length	organism	source_db	hit_rank
AF-B2UR41-F1	0.512	18.3	185	Akkermansia muciniphila ATCC BAA-835	AFDB	1
AF-X1X1X1-F1	0.480	14.0	170	Bacteroides fragilis	AFDB	2
```

`tests/fixtures/parsed_cluster_IgV.tsv`:
```
target_id	raw_tm_score	seq_identity	aln_length	organism	source_db	hit_rank
AF-B2UR41-F1	0.518	19.0	186	Akkermansia muciniphila ATCC BAA-835	AFDB	1
AF-Y2Y2Y2-F1	0.470	12.1	155	Clostridium difficile	AFDB	2
```

`tests/fixtures/parsed_search_full.tsv`:
```
target_id	raw_tm_score	seq_identity	aln_length	organism	source_db	hit_rank
AF-B2UR41-F1	0.520	19.5	186	Akkermansia muciniphila	AFDB	1
AF-Z3Z3Z3-F1	0.460	13.0	160	Faecalibacterium prausnitzii	AFDB	2
AF-K3K3K3-F1	0.450	12.5	158	Methanobrevibacter smithii	AFDB	3
```

`tests/fixtures/parsed_search_IgV.tsv`:
```
target_id	raw_tm_score	seq_identity	aln_length	organism	source_db	hit_rank
AF-X1X1X1-F1	0.488	14.5	172	Bacteroides fragilis	AFDB	1
```

- [ ] **Step 2: Write failing tests**

`tests/test_merge_candidate_pool.py`:
```python
from pathlib import Path
import json
import pytest
import pandas as pd

from scripts.stage1.merge_candidate_pool import merge

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def mock_taxonomy_cache(tmp_path):
    cache = tmp_path / "uniprot.json"
    cache.write_text(json.dumps({
        "B2UR41": {
            "organism": "Akkermansia muciniphila",
            "lineage": [
                {"scientificName": "cellular organisms"},
                {"scientificName": "Bacteria"},
                {"scientificName": "Verrucomicrobiota"},
            ],
        },
        "X1X1X1": {
            "organism": "Bacteroides fragilis",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacteroidota"}],
        },
        "Y2Y2Y2": {
            "organism": "Clostridium difficile",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacillota"}],
        },
        "Z3Z3Z3": {
            "organism": "Faecalibacterium prausnitzii",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacillota"}],
        },
        "K3K3K3": {
            "organism": "Methanobrevibacter smithii",
            "lineage": [{"scientificName": "Archaea"}, {"scientificName": "Methanobacteriota"}],
        },
    }))
    return cache


def test_merge_dedups_and_aggregates_provenance(tmp_path, mock_taxonomy_cache, monkeypatch):
    def fake_get(*a, **k):
        raise AssertionError("no network calls expected; cache should be hot")
    monkeypatch.setattr("requests.get", fake_get)

    out = tmp_path / "candidate_pool.tsv"
    df = merge(
        inputs={
            ("full", "cluster"): FIX / "parsed_cluster_full.tsv",
            ("IgV", "cluster"): FIX / "parsed_cluster_IgV.tsv",
            ("full", "search"): FIX / "parsed_search_full.tsv",
            ("IgV", "search"): FIX / "parsed_search_IgV.tsv",
        },
        out_tsv=out,
        taxonomy_cache=mock_taxonomy_cache,
        taxonomy_filter="Bacteria",
        keep_archaea_flagged=True,
    )
    assert out.exists()
    # B2UR41 appears in 3 parsed inputs -> 1 merged row with 3 provenances
    b2 = df[df["target_id"] == "AF-B2UR41-F1"]
    assert len(b2) == 1
    assert b2.iloc[0]["phylum"] == "Verrucomicrobiota"
    notes = b2.iloc[0]["notes"]
    assert "full/cluster" in notes
    assert "IgV/cluster" in notes
    assert "full/search" in notes
    # Archaea kept and flagged
    arch = df[df["target_id"] == "AF-K3K3K3-F1"]
    assert len(arch) == 1
    assert "archaea_flagged" in arch.iloc[0]["notes"]


def test_merge_columns_match_config_schema(tmp_path, mock_taxonomy_cache):
    out = tmp_path / "pool.tsv"
    df = merge(
        inputs={
            ("full", "cluster"): FIX / "parsed_cluster_full.tsv",
            ("IgV", "cluster"): FIX / "parsed_cluster_IgV.tsv",
            ("full", "search"): FIX / "parsed_search_full.tsv",
            ("IgV", "search"): FIX / "parsed_search_IgV.tsv",
        },
        out_tsv=out,
        taxonomy_cache=mock_taxonomy_cache,
        taxonomy_filter="Bacteria",
        keep_archaea_flagged=True,
    )
    expected = [
        "target_id", "source_db", "query_type", "tool", "tm_score",
        "seq_identity", "aln_length", "organism", "phylum", "hit_rank", "notes",
    ]
    assert list(df.columns) == expected
```

- [ ] **Step 3: Run, verify FAIL**

```powershell
pytest tests/test_merge_candidate_pool.py -v
```

Expected: `ModuleNotFoundError`.

- [ ] **Step 4: Implement merge**

`scripts/stage1/merge_candidate_pool.py`:
```python
"""Merge parsed Foldseek TSVs into a single candidate_pool.tsv.

Aggregation rule: one row per target_id. Provenance (which queries/tools
found this target) is concatenated into `notes`. Best TM-score across
provenances is kept as `tm_score`. Best (lowest) hit_rank is kept.
"""
from __future__ import annotations
import argparse
from pathlib import Path

import pandas as pd
import yaml

from scripts.utils.taxonomy import enrich_organism_phylum


def _aggregate_target(group: pd.DataFrame) -> pd.Series:
    best = group.loc[group["raw_tm_score"].idxmax()]
    provenances = [
        f"{row['query_type']}/{row['tool']}@rank{int(row['hit_rank'])}/tm{row['raw_tm_score']:.3f}"
        for _, row in group.iterrows()
    ]
    return pd.Series({
        "target_id": best["target_id"],
        "source_db": best["source_db"],
        "tm_score": float(best["raw_tm_score"]),
        "seq_identity": best["seq_identity"],
        "aln_length": best["aln_length"],
        "organism_raw": best["organism"],
        "hit_rank": int(group["hit_rank"].min()),
        "query_type": ",".join(sorted({str(q) for q in group["query_type"]})),
        "tool": ",".join(sorted({str(t) for t in group["tool"]})),
        "notes": ";".join(provenances),
    })


def merge(
    inputs: dict[tuple[str, str], Path],
    out_tsv: Path,
    taxonomy_cache: Path,
    taxonomy_filter: str,
    keep_archaea_flagged: bool,
) -> pd.DataFrame:
    frames = []
    for (query_type, tool), path in inputs.items():
        df = pd.read_csv(path, sep="\t")
        df["query_type"] = query_type
        df["tool"] = tool
        frames.append(df)
    all_hits = pd.concat(frames, ignore_index=True)

    # Explicit iteration avoids pandas 2.x groupby+apply duplicate-column issues
    aggregated = []
    for _, group in all_hits.groupby("target_id"):
        aggregated.append(_aggregate_target(group))
    merged = pd.DataFrame(aggregated).reset_index(drop=True)

    # Taxonomy enrichment (uses cache, no network if hot)
    enrich = enrich_organism_phylum(merged["target_id"].tolist(), cache_file=taxonomy_cache)
    merged["organism"] = merged["target_id"].map(lambda t: enrich[t]["organism"] or "")
    merged["phylum"] = merged["target_id"].map(lambda t: enrich[t]["phylum"] or "")
    # Fall back to organism string from raw if UniProt missing
    merged.loc[merged["organism"] == "", "organism"] = merged["organism_raw"].fillna("")

    # Taxonomy filter
    def _classify(row):
        ph = row["phylum"]
        if ph in ("Methanobacteriota", "Euryarchaeota", "Thermoproteota", "Asgardarchaeota"):
            return "archaea"
        # Heuristic: if phylum field is set and organism doesn't contain "Archaea", treat as bacteria
        if ph:
            return "bacteria"
        return "unknown"

    merged["_kingdom"] = merged.apply(_classify, axis=1)
    if taxonomy_filter == "Bacteria":
        if keep_archaea_flagged:
            merged.loc[merged["_kingdom"] == "archaea", "notes"] = (
                merged.loc[merged["_kingdom"] == "archaea", "notes"] + ";archaea_flagged"
            )
            mask = merged["_kingdom"].isin(["bacteria", "archaea", "unknown"])
        else:
            mask = merged["_kingdom"] == "bacteria"
        merged = merged[mask].copy()

    # Final column order matches config.yaml stage1.candidate_pool_schema
    out = merged[[
        "target_id", "source_db", "query_type", "tool", "tm_score",
        "seq_identity", "aln_length", "organism", "phylum", "hit_rank", "notes",
    ]].copy()
    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    paths = cfg["paths"]
    parsed_dir = Path(paths["stage1_parsed"])
    inputs = {
        ("full", "cluster"): parsed_dir / "parsed_cluster_full.tsv",
        ("IgV", "cluster"): parsed_dir / "parsed_cluster_IgV.tsv",
        ("full", "search"): parsed_dir / "parsed_search_full.tsv",
        ("IgV", "search"): parsed_dir / "parsed_search_IgV.tsv",
    }
    missing = [k for k, v in inputs.items() if not v.exists()]
    if missing:
        raise SystemExit(f"Missing parsed inputs: {missing}. Run parse_foldseek_result.py first.")
    cache = Path(paths["cache_dir"]) / "uniprot_lineage.json"
    out = merge(
        inputs=inputs,
        out_tsv=Path(paths["stage1_pool"]),
        taxonomy_cache=cache,
        taxonomy_filter=cfg["stage1"]["taxonomy_filter"],
        keep_archaea_flagged=cfg["stage1"]["keep_archaea_flagged"],
    )
    print(f"Wrote {len(out)} candidates → {paths['stage1_pool']}")
    print(f"Phyla covered: {sorted(set(out['phylum'].dropna()) - {''})}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 5: Run tests, verify PASS**

```powershell
pytest tests/test_merge_candidate_pool.py -v
```

Expected: 2 PASS.

- [ ] **Step 6: Commit**

```powershell
git add scripts/stage1/merge_candidate_pool.py
git add tests/test_merge_candidate_pool.py tests/fixtures/parsed_*.tsv
git commit -m "feat(stage1): merge_candidate_pool with provenance aggregation + taxonomy filter"
```

---

## Task 12: Stage 1 execution runbook

This task is mostly human action. The agent's job is to run the scripts after the user has done the manual web uploads.

- [ ] **Step 1: Verify reference PDBs exist**

```powershell
ls data/refs/5JDS_*.pdb
```

Expected: 3 files. If missing, re-run Task 8 Step 5.

- [ ] **Step 2: HUMAN ACTION — submit queries to cluster.foldseek.com**

User opens https://cluster.foldseek.com in a browser:
1. Upload `data/refs/5JDS_full.pdb` → wait for results → download TSV → save as `results/stage1_online/cluster_foldseek/raw_cluster_full.tsv`
2. Upload `data/refs/5JDS_IgV.pdb` → wait for results → download TSV → save as `results/stage1_online/cluster_foldseek/raw_cluster_IgV.tsv`

Verify:
```powershell
ls results/stage1_online/cluster_foldseek/
```
Expected: 2 raw_cluster_*.tsv files, each non-empty.

- [ ] **Step 3: HUMAN ACTION — submit queries to search.foldseek.com**

User opens https://search.foldseek.com:
1. Upload `data/refs/5JDS_full.pdb` → save result as `results/stage1_online/search_foldseek/raw_search_full.tsv`
2. Upload `data/refs/5JDS_IgV.pdb` → save result as `results/stage1_online/search_foldseek/raw_search_IgV.tsv`

(search.foldseek.com can take 30 min to several hours per query. Don't close the browser tab.)

Verify:
```powershell
ls results/stage1_online/search_foldseek/
```
Expected: 2 raw_search_*.tsv files.

- [ ] **Step 4: Parse all four raw TSVs**

```powershell
python scripts/stage1/parse_foldseek_result.py results/stage1_online/cluster_foldseek/raw_cluster_full.tsv results/stage1_online/parsed/parsed_cluster_full.tsv
python scripts/stage1/parse_foldseek_result.py results/stage1_online/cluster_foldseek/raw_cluster_IgV.tsv  results/stage1_online/parsed/parsed_cluster_IgV.tsv
python scripts/stage1/parse_foldseek_result.py results/stage1_online/search_foldseek/raw_search_full.tsv  results/stage1_online/parsed/parsed_search_full.tsv
python scripts/stage1/parse_foldseek_result.py results/stage1_online/search_foldseek/raw_search_IgV.tsv   results/stage1_online/parsed/parsed_search_IgV.tsv
```

Each command prints `Parsed N hits → ...`. If any fails with "No target column", the web tool's TSV schema has changed — open the raw TSV, look at the header, and add the new alias to `COLUMN_ALIASES` in `parse_foldseek_result.py`, then re-run.

- [ ] **Step 5: Merge into candidate_pool.tsv**

```powershell
python scripts/stage1/merge_candidate_pool.py
```

Expected: prints `Wrote N candidates → results/stage1_online/candidate_pool.tsv` and lists phyla. First run may take minutes (UniProt API calls); subsequent runs are fast (cache hits).

- [ ] **Step 6: Run Tier 1 rediscovery check**

```powershell
python - <<'PY'
import pandas as pd
pool = pd.read_csv("results/stage1_online/candidate_pool.tsv", sep="\t")
tier1 = pd.read_csv("data/tier1_groundtruth.tsv", sep="\t")
print(f"Pool size: {len(pool)}")
print(f"Phyla in pool: {sorted(set(pool['phylum'].dropna()) - {''})}")
print(f"Phyla count: {len(set(pool['phylum'].dropna()) - {''})}")
print()
print("Tier 1 rediscovery:")
n_found = 0
for _, row in tier1.iterrows():
    acc = row["uniprot_id"]
    hits = pool[pool["target_id"].str.contains(acc, na=False)]
    status = "FOUND" if len(hits) else "MISSING"
    if len(hits): n_found += 1
    print(f"  [{status}] {acc} ({row['organism']}) — evidence={row['evidence_type']}")
print(f"\nTier 1 hit rate: {n_found}/{len(tier1)}")
assert n_found >= 1, "Stage 1 success criterion failed: 0 Tier 1 hits"
PY
```

Expected: at least 1 of 3 Tier 1 candidates is `[FOUND]`. If `n_found == 0`, **do not proceed to Stage 2** — investigate per spec §8.3 (likely cross-kingdom Foldseek sensitivity issue).

- [ ] **Step 7: Commit parsed and merged outputs**

```powershell
git add results/stage1_online/parsed/*.tsv results/stage1_online/candidate_pool.tsv
git commit -m "data(stage1): parsed Foldseek results and merged candidate_pool.tsv"
```

(Raw downloads are gitignored.)

---

## **HUMAN CHECKPOINT B — candidate_pool.tsv review**

Before triggering Stage 2 brainstorming, the user reviews:

- ✅ At least 1 of 3 Tier 1 candidates (B2UR41/P19809/P0DJM0) is in `candidate_pool.tsv` — **required** (revised; see `docs/decisions/tier1_selection.md`)
- ✅ Pool size in 200–5000 — flag if outside this range
- ✅ At least 3 phyla covered
- ✅ Manually spot-check 5–10 top-TM-score rows: do organisms look plausible (gut bacteria, not contamination)?

If any check fails, write `docs/decisions/stage1_debug_2026-05-14.md` and pause before Stage 2.

After all checks pass, the project is ready for Stage 2 brainstorming. Start that with:
> "Stage 1 candidate_pool.tsv is ready. Let's brainstorm Stage 2 (local Foldseek + MMseqs2)."

---

## Final commit

- [ ] **Step 1: Verify all tests pass**

```powershell
pytest tests/ -v -m "not network"
```

Expected: all tests PASS.

- [ ] **Step 2: Tag this milestone**

```powershell
git tag stage1-complete
```

- [ ] **Step 3: Update CLAUDE.md decision log**

Add to the "决策日志" section at the bottom of `CLAUDE.md`:
```
- [2026-05-14] Stage 0 + Stage 1 design (spec + plan) approved; bootstrap done; candidate_pool.tsv generated.
```

```powershell
git add CLAUDE.md
git commit -m "docs: update CLAUDE.md decision log with Stage 0+1 completion"
```
