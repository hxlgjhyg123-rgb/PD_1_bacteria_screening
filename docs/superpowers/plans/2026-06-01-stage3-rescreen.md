# Stage 3 Rescreen Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Rescreen 2013 candidates (123 AFDB strict + 18 MGnify_unknown + 1872 AFDB lost in Stage 2 + 8 controls) with parallel AF2-Multimer and Boltz-2 (both at MSA + 12 recycles), apply combined ipTM + interface-site gate to produce `results/stage4/rescreen_v2.tsv`, then hand top hits to user-side AF3 web for gold-standard verification.

**Architecture:** Three-tier funnel. Tier 1 dispatches AF2 (ColabFold) and Boltz-2 in parallel on Modal A10G with 16-way concurrency, each writing rank_001 structures + per-prediction ipTM to a Modal Volume. Tier 2 (local, deterministic) parses results, computes canonical PD-1 residue overlap and 4ZQK-frame spatial overlap with PD-L1, applies the combined gate. Tier 3 prepares an AF3 web batch JSON for the user; after they upload + download, an integrator merges results.

**Tech Stack:** Python 3.12 (conda env `pdl1`), Modal (A10G), localcolabfold (AF2-Multimer v3), Boltz-2 v2.1.1, Biopython (PDBParser, NeighborSearch, Superimposer), pytest, EBI BLAST via Modal forwarding.

**Reference spec:** [docs/superpowers/specs/2026-06-01-stage3-rescreen-design.md](../specs/2026-06-01-stage3-rescreen-design.md)

---

## File Structure

```
scripts/stage4/
├── __init__.py
├── build_rescreen_manifest.py      # T2: produces results/stage4/rescreen_manifest.tsv
├── fetch_missing_structures.py     # T3: pulls 1872 missing AFDB PDBs
├── tier2_interface.py              # T4-T6: pure interface/spatial/gate functions
├── run_colabfold_rescreen.py       # T7: Modal AF2 batch (adapts run_colabfold_adhoc.py)
├── run_boltz2_rescreen.py          # T8: Modal Boltz-2 batch with 12 recycles
├── tier2_consolidate.py            # T10: scan Tier 1 outputs → rescreen_v2.tsv
├── prepare_af3_tier3.py            # T12: AF3 web batch JSON
└── integrate_af3_results.py        # T13: merge AF3 ZIPs into rescreen_v2.tsv

tests/stage4/
├── __init__.py
├── test_tier2_interface.py         # tests for T4-T6 pure functions
└── test_build_manifest.py          # T2 smoke test

results/stage4/                     # all run outputs
├── rescreen_manifest.tsv
├── rescreen_v2.tsv                  # final consolidated output
├── rescreen_v2_all_predictions.tsv  # per-prediction ipTM/pTM for distribution
├── structures/{af2,boltz}/rank_001/<id>.pdb
└── tier3_af3/                       # AF3 batch JSON + downloads

docs/superpowers/plans/2026-06-01-stage3-rescreen.md  # this file
```

---

## Task 1: Scaffolding + Modal spending cap

**Files:**
- Create: `scripts/stage4/__init__.py`
- Create: `tests/stage4/__init__.py`
- Create: `results/stage4/.gitkeep`

- [ ] **Step 1: Create empty package files**

```bash
cd /home/brook/projects/PD_1_bacteria_screening
mkdir -p scripts/stage4 tests/stage4 results/stage4
: > scripts/stage4/__init__.py
: > tests/stage4/__init__.py
: > results/stage4/.gitkeep
```

- [ ] **Step 2: Set Modal spending cap (user-side action, document only)**

Print explicit instruction for user to run in browser:

```
Open https://modal.com/settings/billing → Set spending cap to $500.
This is a hard cap; Modal pauses on reach. Without this, billing has no upper bound.
```

The plan executor announces this and asks the user to confirm before proceeding to Task 9 (the first cloud dispatch).

- [ ] **Step 3: Commit scaffolding**

```bash
git add scripts/stage4/__init__.py tests/stage4/__init__.py results/stage4/.gitkeep
git commit -m "chore(stage4): scaffold rescreen package"
```

---

## Task 2: Build candidate manifest

**Files:**
- Create: `scripts/stage4/build_rescreen_manifest.py`
- Create: `tests/stage4/test_build_manifest.py`
- Output: `results/stage4/rescreen_manifest.tsv` (columns: target_id, source, sequence, has_local_pdb)

The manifest is the input to Tier 1. Sources:
- **afdb_stage2_strict** (123): from `results/stage2/stage2_pool_gut_strict.tsv` filter `target_id` starts with `AF-`
- **mgnify_unknown** (18): from `results/stage3/cross_validation.tsv` where `origin == "mgnify_unknown"`
- **afdb_stage1_lost** (1872): from `results/stage1_online/candidate_pool.tsv` where `target_id` starts with `AF-` AND not in afdb_stage2_strict
- **control_positive** (8): the 7 strong binders from cross_validation.tsv (chai_pass=True) + A0A7W6HUA9 (`AF-A0A7W6HUA9-F1-model_v6`)
- **control_negative** (1): A0A316RCM8 564-650 (use stored sequence; this is not from AFDB)

- [ ] **Step 1: Write failing test for manifest assembly**

```python
# tests/stage4/test_build_manifest.py
import pandas as pd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.build_rescreen_manifest import build_manifest

def test_manifest_has_required_columns(tmp_path):
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    assert set(["target_id", "source", "sequence", "has_local_pdb"]).issubset(df.columns)

def test_manifest_source_counts():
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    counts = df["source"].value_counts().to_dict()
    # Allow ±5 tolerance for any post-hoc filtering of malformed entries
    assert 118 <= counts.get("afdb_stage2_strict", 0) <= 128
    assert 15 <= counts.get("mgnify_unknown", 0) <= 22
    assert 1850 <= counts.get("afdb_stage1_lost", 0) <= 1900
    assert counts.get("control_positive", 0) == 8
    assert counts.get("control_negative", 0) == 1

def test_manifest_no_duplicates():
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    assert df["target_id"].duplicated().sum() == 0
```

- [ ] **Step 2: Run test, expect import error**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_build_manifest.py -v
```
Expected: ImportError for `build_manifest`.

- [ ] **Step 3: Implement build_manifest**

```python
# scripts/stage4/build_rescreen_manifest.py
"""Build the rescreen manifest: candidate_id, source tag, sequence, local-PDB flag."""
from __future__ import annotations
from pathlib import Path
import sys
import pandas as pd

A0A316RCM8_SEQ = (
    "NPAKKIVAAKKKINTKKGKTVKIVIKVAAKNPKKVTTDAVKVSGKKIKVKKITKKAGKITI"
    "KVKALKKGKRIVKIKVGKASTKVTLNVR"
)
A0A316RCM8_ID = "A0A316RCM8_564_650"
A0A7W6HUA9_ID = "AF-A0A7W6HUA9-F1-model_v6"


def _extract_seq(pdb_path: Path) -> str | None:
    """Return chain-A CA sequence from a PDB; None if missing."""
    if not pdb_path.exists():
        return None
    from scripts.utils.pdb_io import extract_chain_residues
    rows = extract_chain_residues(pdb_path, chain="A")
    return "".join(r[1] for r in rows) if rows else None


def build_manifest(
    stage2_strict: str,
    cross_val: str,
    stage1_pool: str,
    structures_root: str = "data/structures",
) -> pd.DataFrame:
    structures_root = Path(structures_root)
    rows: list[dict] = []

    # afdb_stage2_strict (123)
    s2 = pd.read_csv(stage2_strict, sep="\t")
    strict_afdb = set(s2[s2["target_id"].str.startswith("AF-")]["target_id"])
    for tid in sorted(strict_afdb):
        pdb = structures_root / "afdb" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "afdb_stage2_strict",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

    # mgnify_unknown (18)
    cv = pd.read_csv(cross_val, sep="\t")
    mgu = cv[cv["origin"] == "mgnify_unknown"]["target_id"].tolist()
    for tid in mgu:
        pdb = structures_root / "mgnify" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "mgnify_unknown",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

    # afdb_stage1_lost (1872): in stage 1 AFDB, NOT in stage2 strict
    s1 = pd.read_csv(stage1_pool, sep="\t")
    s1_afdb = set(s1[s1["target_id"].str.startswith("AF-")]["target_id"])
    lost = sorted(s1_afdb - strict_afdb)
    for tid in lost:
        pdb = structures_root / "afdb" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "afdb_stage1_lost",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

    # control_positive (8): 7 strong binders from cross_val (chai_pass=True) + A0A7W6HUA9
    pos = cv[cv["chai_pass"] == True]["target_id"].tolist()
    for tid in pos[:7]:
        pdb_dir = "afdb" if str(tid).startswith("AF-") else "mgnify"
        pdb = structures_root / pdb_dir / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "control_positive",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})
    # +A0A7W6HUA9 (already in afdb_stage2_strict but tag override for clarity)
    a7_pdb = structures_root / "afdb" / f"{A0A7W6HUA9_ID}.pdb"
    rows.append({"target_id": A0A7W6HUA9_ID + "_ctrl",
                 "source": "control_positive",
                 "sequence": _extract_seq(a7_pdb), "has_local_pdb": a7_pdb.exists()})

    # control_negative (1): A0A316RCM8 564-650 (sequence supplied, no PDB needed)
    rows.append({"target_id": A0A316RCM8_ID, "source": "control_negative",
                 "sequence": A0A316RCM8_SEQ, "has_local_pdb": False})

    df = pd.DataFrame(rows)
    df = df.drop_duplicates(subset=["target_id"], keep="first").reset_index(drop=True)
    return df


def main():
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    out = Path("results/stage4/rescreen_manifest.tsv")
    df.to_csv(out, sep="\t", index=False)
    print(f"[OK] {len(df)} candidates -> {out}")
    print(df["source"].value_counts())
    missing = df[df["has_local_pdb"] == False]
    print(f"\nMissing local PDB: {len(missing)} candidates (Task 3 will fetch)")


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run test, expect pass**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_build_manifest.py -v
```
Expected: 3/3 pass.

- [ ] **Step 5: Run script, inspect output**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/build_rescreen_manifest.py
wc -l results/stage4/rescreen_manifest.tsv
head -2 results/stage4/rescreen_manifest.tsv
```
Expected: ~2014 lines (header + ~2013 rows), source distribution roughly 123/18/1872/8/1.

- [ ] **Step 6: Commit**

```bash
git add scripts/stage4/build_rescreen_manifest.py tests/stage4/test_build_manifest.py results/stage4/rescreen_manifest.tsv
git commit -m "feat(stage4): build rescreen manifest (2013 candidates: 123+18+1872+9 controls)"
```

---

## Task 3: Fetch missing AFDB structures

**Files:**
- Create: `scripts/stage4/fetch_missing_structures.py`
- Modifies: `data/structures/afdb/<id>.pdb` (creates ~1872 files)

The 1872 `afdb_stage1_lost` candidates likely lack local PDBs. AFDB API pattern: `https://alphafold.ebi.ac.uk/files/<id>.pdb` where id is `AF-<UniProt>-F1-model_v<N>`.

- [ ] **Step 1: Implement fetcher**

```python
# scripts/stage4/fetch_missing_structures.py
"""Fetch missing AFDB PDBs for the rescreen manifest. Resilient to flaky CN→EBI."""
from __future__ import annotations
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pandas as pd
import requests

AFDB = "https://alphafold.ebi.ac.uk/files"


def fetch_one(target_id: str, out_dir: Path, retries: int = 4) -> tuple[str, str]:
    out = out_dir / f"{target_id}.pdb"
    if out.exists() and out.stat().st_size > 1024:
        return target_id, "cached"
    url = f"{AFDB}/{target_id}.pdb"
    for i in range(retries):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200 and len(r.content) > 1024:
                out.write_bytes(r.content)
                return target_id, "ok"
            if r.status_code == 404:
                return target_id, "404"
        except Exception as e:
            if i == retries - 1:
                return target_id, f"err:{type(e).__name__}"
            time.sleep(min(2**i, 15))
    return target_id, "timeout"


def main():
    df = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    need = df[(df["has_local_pdb"] == False) & (df["target_id"].str.startswith("AF-"))]
    print(f"missing: {len(need)} AFDB structures")
    out_dir = Path("data/structures/afdb")
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {"ok": 0, "cached": 0, "404": 0, "err": 0, "timeout": 0}
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(fetch_one, t, out_dir): t for t in need["target_id"]}
        for i, f in enumerate(as_completed(futs), 1):
            tid, status = f.result()
            key = status if status in results else "err"
            results[key] += 1
            if i % 50 == 0:
                print(f"  [{i}/{len(need)}] {results}")
    print(f"\n[DONE] {results}")
    # update manifest has_local_pdb flag
    df["has_local_pdb"] = df["target_id"].apply(
        lambda t: (out_dir / f"{t}.pdb").exists() if str(t).startswith("AF-") else df.loc[df["target_id"]==t, "has_local_pdb"].iloc[0]
    )
    df.to_csv("results/stage4/rescreen_manifest.tsv", sep="\t", index=False)
    n_with = (df["has_local_pdb"] == True).sum()
    print(f"manifest updated: {n_with}/{len(df)} have local PDB")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Run fetcher**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/fetch_missing_structures.py
```
Expected: ~85-95% success rate (some AFDB entries may be 404 if version mismatched or deprecated). Wall time: ~15-30 min for ~1800 fetches at 16 threads from CN.

- [ ] **Step 3: Spot-check a fetched file**

```bash
ls -la data/structures/afdb/AF-A0A7W6HUA9-F1-model_v6.pdb
grep -c "^ATOM" data/structures/afdb/AF-A0A7W6HUA9-F1-model_v6.pdb
```
Expected: file ~150KB, ~1000+ ATOM lines.

- [ ] **Step 4: Update sequences in manifest for newly-fetched**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/build_rescreen_manifest.py
```
Re-runs the manifest build, this time populates sequences for newly-fetched PDBs.
Expected: # with `sequence` non-null jumps significantly.

- [ ] **Step 5: Commit**

```bash
git add scripts/stage4/fetch_missing_structures.py results/stage4/rescreen_manifest.tsv
# Don't add the PDBs themselves; data/structures/ already in .gitignore
git commit -m "feat(stage4): fetch missing AFDB structures for 1872 stage1-lost candidates"
```

---

## Task 4: tier2_interface — canonical residue analyzer (TDD)

**Files:**
- Create: `scripts/stage4/tier2_interface.py` (start)
- Create: `tests/stage4/test_tier2_interface.py`
- Test fixtures: existing `data/refs/4ZQK_complex.pdb` and `results/stage3/adhoc/A0A7W6HUA9_pdl1/.../unrelaxed_rank_001*.pdb`

Canonical PD-1 → PD-L1 binding residues (UniProt Q15116 numbering, from 4ZQK + literature):
```python
CANONICAL_PD1_TO_PDL1 = {66, 68, 78, 85, 86, 131, 132, 134, 136}
BROAD_PD1_TO_PDL1 = {64, 66, 68, 74, 75, 76, 77, 78, 84, 85, 86, 87, 88, 120,
                     121, 122, 124, 126, 128, 130, 131, 132, 133, 134, 135, 136}
```

- [ ] **Step 1: Write failing test for `interface_pd1_residues`**

```python
# tests/stage4/test_tier2_interface.py
import glob
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.tier2_interface import (
    interface_pd1_residues,
    CANONICAL_PD1_TO_PDL1,
)

A0A7W6HUA9_PDB = glob.glob(
    "results/stage3/adhoc/A0A7W6HUA9_pdl1/**/*_unrelaxed_rank_001_*.pdb",
    recursive=True
)[0]

def test_interface_pd1_residues_a0a7w6hua9():
    """A0A7W6HUA9 rank_001 should hit canonical PD-1 footprint 7/9."""
    pd1_resi, query_resi = interface_pd1_residues(
        A0A7W6HUA9_PDB,
        pd1_chain="A",
        query_chain="B",
        pd1_uniprot_offset=24,  # construct starts at UniProt 25
        cutoff_A=4.5,
    )
    canon_hits = sorted(set(pd1_resi) & CANONICAL_PD1_TO_PDL1)
    assert len(canon_hits) == 7, f"expected 7 canonical hits, got {canon_hits}"
    # specific residues we observed in the audit
    for r in (66, 68, 78, 85, 132, 134, 136):
        assert r in canon_hits, f"missing canonical residue {r}"

def test_interface_returns_sorted_lists():
    pd1, q = interface_pd1_residues(
        A0A7W6HUA9_PDB, "A", "B", pd1_uniprot_offset=24
    )
    assert pd1 == sorted(pd1)
    assert q == sorted(q)
    assert len(pd1) > 0 and len(q) > 0
```

- [ ] **Step 2: Run test, expect failure**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py -v
```
Expected: ImportError on `tier2_interface`.

- [ ] **Step 3: Implement `interface_pd1_residues`**

```python
# scripts/stage4/tier2_interface.py
"""Tier 2 pure functions: interface residue analysis + spatial overlap + gate."""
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

    pd1_uniprot_offset: PDB resseq + offset = UniProt number.
    For construct residues 25-170 of Q15116, offset = 24.
    """
    model = _parser.get_structure("x", pdb_path)[0]
    pd1 = list(model[pd1_chain])
    query = list(model[query_chain])
    pd1_atoms = [a for r in pd1 for a in r if a.element != "H"]
    ns = NeighborSearch(pd1_atoms)
    pd1_iface, q_iface = set(), set()
    for r in query:
        for a in r:
            if a.element == "H":
                continue
            for nb in ns.search(a.coord, cutoff_A):
                pd1_iface.add(nb.get_parent().id[1])
                q_iface.add(r.id[1])
    return (sorted(i + pd1_uniprot_offset for i in pd1_iface),
            sorted(q_iface))
```

- [ ] **Step 4: Run test, expect pass**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py -v
```
Expected: both tests pass. (The audit found exactly 7 canonical hits: 66, 68, 78, 85, 132, 134, 136. Missing: 86, 131.)

- [ ] **Step 5: Commit**

```bash
git add scripts/stage4/tier2_interface.py tests/stage4/test_tier2_interface.py
git commit -m "feat(stage4): tier2 canonical PD-1 interface residue analyzer (TDD)"
```

---

## Task 5: tier2_interface — spatial overlap with PD-L1 (TDD)

**Files:**
- Modify: `scripts/stage4/tier2_interface.py` (add function)
- Modify: `tests/stage4/test_tier2_interface.py` (add test)

The audit found A0A7W6HUA9 occupies 89% of PD-L1's spatial position after superposing PD-1 onto 4ZQK PD-1.

- [ ] **Step 1: Write failing test for `spatial_overlap_with_pdl1`**

Append to `tests/stage4/test_tier2_interface.py`:

```python
from scripts.stage4.tier2_interface import spatial_overlap_with_pdl1

def test_spatial_overlap_a0a7w6hua9():
    """A0A7W6HUA9: 89% of query Cα within 5A of PD-L1 Cα in 4ZQK frame."""
    pct = spatial_overlap_with_pdl1(
        pred_pdb=A0A7W6HUA9_PDB,
        pred_pd1_chain="A",
        pred_query_chain="B",
        ref_4zqk="data/refs/4ZQK_complex.pdb",
        ref_pd1_chain="B",
        ref_pdl1_chain="A",
        cutoff_A=5.0,
    )
    assert 80 <= pct <= 95, f"expected 80-95% overlap, got {pct:.1f}%"
```

- [ ] **Step 2: Run test, expect failure**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py::test_spatial_overlap_a0a7w6hua9 -v
```
Expected: ImportError on `spatial_overlap_with_pdl1`.

- [ ] **Step 3: Implement `spatial_overlap_with_pdl1`**

Append to `scripts/stage4/tier2_interface.py`:

```python
import numpy as np
from Bio.PDB import Superimposer

_AA3to1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLU":"E","GLN":"Q",
           "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
           "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}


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
```

- [ ] **Step 4: Run test, expect pass**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py -v
```
Expected: all 3 tests pass.

- [ ] **Step 5: Commit**

```bash
git add scripts/stage4/tier2_interface.py tests/stage4/test_tier2_interface.py
git commit -m "feat(stage4): tier2 spatial overlap analyzer vs 4ZQK PD-L1 (TDD)"
```

---

## Task 6: tier2_interface — combined gate function (TDD)

**Files:**
- Modify: `scripts/stage4/tier2_interface.py` (add function)
- Modify: `tests/stage4/test_tier2_interface.py` (add tests)

- [ ] **Step 1: Write failing tests for `tier2_gate`**

Append to `tests/stage4/test_tier2_interface.py`:

```python
from scripts.stage4.tier2_interface import tier2_gate

def test_gate_passes_when_both_tools_and_canonical():
    row = {"af2_iptm": 0.85, "boltz_iptm": 0.62, "canonical_hits": 7, "spatial_overlap_pct": 89}
    assert tier2_gate(row) is True

def test_gate_passes_with_spatial_only():
    """Canonical < 3 but spatial overlap ≥50% and both ipTM ≥0.6 → pass."""
    row = {"af2_iptm": 0.7, "boltz_iptm": 0.62, "canonical_hits": 2, "spatial_overlap_pct": 65}
    assert tier2_gate(row) is True

def test_gate_fails_low_iptm():
    row = {"af2_iptm": 0.55, "boltz_iptm": 0.7, "canonical_hits": 5, "spatial_overlap_pct": 60}
    assert tier2_gate(row) is False

def test_gate_fails_no_site_evidence():
    """Both ipTM ≥0.6 but no canonical hits and low spatial → off-target dock, fail."""
    row = {"af2_iptm": 0.92, "boltz_iptm": 0.65, "canonical_hits": 0, "spatial_overlap_pct": 15}
    assert tier2_gate(row) is False

def test_gate_handles_missing_keys():
    """Missing one tool's score → fail-closed."""
    row = {"af2_iptm": 0.85, "boltz_iptm": None, "canonical_hits": 7, "spatial_overlap_pct": 89}
    assert tier2_gate(row) is False
```

- [ ] **Step 2: Run, expect ImportError**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py -v
```

- [ ] **Step 3: Implement `tier2_gate`**

Append to `scripts/stage4/tier2_interface.py`:

```python
def tier2_gate(row: dict, iptm_threshold: float = 0.6,
               canonical_hit_min: int = 3,
               spatial_overlap_min: float = 50.0) -> bool:
    """Spec 4.2 combined gate.

    Pass = (af2_iptm >= 0.6 AND boltz_iptm >= 0.6)
           AND (canonical_hits >= 3 OR spatial_overlap_pct >= 50)
    """
    af2 = row.get("af2_iptm")
    bz = row.get("boltz_iptm")
    if af2 is None or bz is None:
        return False
    try:
        if not (float(af2) >= iptm_threshold and float(bz) >= iptm_threshold):
            return False
    except (TypeError, ValueError):
        return False
    ch = row.get("canonical_hits", 0) or 0
    so = row.get("spatial_overlap_pct", 0) or 0
    return (ch >= canonical_hit_min) or (so >= spatial_overlap_min)
```

- [ ] **Step 4: Run, expect all pass**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python -m pytest tests/stage4/test_tier2_interface.py -v
```
Expected: 8 tests pass.

- [ ] **Step 5: Commit**

```bash
git add scripts/stage4/tier2_interface.py tests/stage4/test_tier2_interface.py
git commit -m "feat(stage4): tier2 combined ipTM+site gate (TDD)"
```

---

## Task 7: Tier 1A — ColabFold AF2 batch runner on Modal

**Files:**
- Create: `scripts/stage4/run_colabfold_rescreen.py` (adapts `run_colabfold_adhoc.py`)
- Volume: `pdl1-stage4-af2` (new)
- Output dir: `results/stage4/structures/af2/`

Pattern: Modal `App` with `predict_complex` function, `local_entrypoint` dispatches `.map()` over the manifest. Each prediction writes `{tid}_rank_001.pdb` + `{tid}_scores.json` to the volume; local entrypoint downloads via `.map()` return values OR via post-run volume sync.

- [ ] **Step 1: Implement the Modal app + function**

```python
# scripts/stage4/run_colabfold_rescreen.py
"""Tier 1A: AF2-Multimer ColabFold batch rescreen on Modal A10G.

Settings (per spec 4.1): alphafold2_multimer_v3, MSA mmseqs2_uniref_env,
12 recycles, 5 models, 1 seed. Output: rank_001 PDB + scores per candidate.
"""
from __future__ import annotations
import json
import sys
from pathlib import Path
import modal
import pandas as pd

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)
APP = modal.App("pdl1-stage4-af2-rescreen")
IMAGE = (
    modal.Image.debian_slim(python_version="3.10")
    .apt_install("git", "wget", "curl", "aria2", "gawk", "tar", "bzip2",
                 "libgomp1", "libstdc++6")
    .run_commands(
        "mkdir -p /opt/cf && cd /opt/cf && "
        "wget -q https://raw.githubusercontent.com/YoshitakaMo/localcolabfold/main/install_colabbatch_linux.sh && "
        "bash install_colabbatch_linux.sh",
    )
)
CF_BIN = "/opt/cf/localcolabfold/colabfold-conda/bin"
OUTVOL = modal.Volume.from_name("pdl1-stage4-af2", create_if_missing=True)


@APP.function(image=IMAGE, gpu="A10G", timeout=2400, memory=32768,
              volumes={"/out": OUTVOL}, retries=1)
def predict_af2(target_id: str, query_seq: str) -> dict:
    import os, subprocess, tempfile, glob, statistics, traceback
    os.environ["PATH"] = CF_BIN + ":" + os.environ.get("PATH", "")
    outv = Path("/out")
    out_pdb = outv / f"{target_id}_rank_001.pdb"
    out_json = outv / f"{target_id}_scores.json"
    if out_pdb.exists() and out_json.exists():
        return {"target_id": target_id, "status": "cached"}
    try:
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            fasta = td / "in.fasta"
            fasta.write_text(f">{target_id}\n{PD1_ECD_SEQ}:{query_seq}\n")
            out = td / "out"
            out.mkdir()
            r = subprocess.run(
                [f"{CF_BIN}/colabfold_batch",
                 "--num-recycle", "12",
                 "--num-models", "5",
                 "--model-type", "alphafold2_multimer_v3",
                 "--msa-mode", "mmseqs2_uniref_env",
                 str(fasta), str(out)],
                capture_output=True, text=True, timeout=2100,
            )
            if r.returncode != 0:
                raise RuntimeError(f"colabfold rc={r.returncode}\n"
                                   f"STDERR:\n{r.stderr[-2000:]}")
            score_files = sorted(out.glob("*_scores_rank_001_*.json"))
            pdb_files = sorted(out.glob("*_unrelaxed_rank_001_*.pdb"))
            if not score_files or not pdb_files:
                raise FileNotFoundError("no rank_001 outputs")
            all_scores = []
            for sf in sorted(out.glob("*_scores_rank_*.json")):
                d = json.loads(sf.read_text())
                all_scores.append({"iptm": d.get("iptm"),
                                   "ptm": d.get("ptm")})
            top = json.loads(score_files[0].read_text())
            mean_plddt = (float(statistics.mean(top.get("plddt", [])))
                          if top.get("plddt") else 0.0)
            out_pdb.write_bytes(pdb_files[0].read_bytes())
            out_json.write_text(json.dumps({
                "target_id": target_id,
                "iptm": float(top.get("iptm", 0)),
                "ptm": float(top.get("ptm", 0)),
                "mean_plddt": mean_plddt,
                "all_models": all_scores,
            }))
            OUTVOL.commit()
            return {"target_id": target_id, "status": "ok",
                    "iptm": float(top.get("iptm", 0))}
    except Exception:
        err = outv / f"{target_id}_error.txt"
        err.write_text(traceback.format_exc())
        OUTVOL.commit()
        return {"target_id": target_id, "status": "error"}


@APP.local_entrypoint()
def main(manifest: str = "results/stage4/rescreen_manifest.tsv",
        limit: int = 0):
    df = pd.read_csv(manifest, sep="\t")
    df = df[df["sequence"].notna() & (df["sequence"] != "")]
    if limit > 0:
        df = df.head(limit)
    inputs = list(zip(df["target_id"].tolist(), df["sequence"].tolist()))
    print(f"dispatching {len(inputs)} AF2 jobs (12 recycles, 5 models)")
    ok = err = cached = 0
    for r in predict_af2.map([i[0] for i in inputs], [i[1] for i in inputs]):
        if r["status"] == "ok": ok += 1
        elif r["status"] == "cached": cached += 1
        else: err += 1
    print(f"[DONE] ok={ok} cached={cached} err={err}")
```

- [ ] **Step 2: Smoke test on 1 control (positive)**

```bash
cd /home/brook/projects/PD_1_bacteria_screening
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/modal run --detach \
  scripts/stage4/run_colabfold_rescreen.py --limit 1
```
Expected: dispatches, runs ~10-15 min on A10G, ipTM>0.6 for A0A7W6HUA9-equivalent (or whichever the first manifest row is). Verify by:

```bash
/home/brook/miniconda3/envs/pdl1/bin/modal volume get pdl1-stage4-af2 \
  $(ls results/stage4/rescreen_manifest.tsv | head -1) /tmp/check_pdb
```

- [ ] **Step 3: Commit**

```bash
git add scripts/stage4/run_colabfold_rescreen.py
git commit -m "feat(stage4): AF2 ColabFold batch rescreen runner (Modal A10G, 12 recycles)"
```

---

## Task 8: Tier 1B — Boltz-2 batch with 12 recycles

**Files:**
- Create: `scripts/stage4/run_boltz2_rescreen.py` (copy from `scripts/stage3/run_boltz2_batch.py` with parameter changes)
- Volume: `pdl1-stage4-boltz` (new)

Changes vs stage3 version:
- `--recycling_steps` 3 → **12**
- `--diffusion_samples` 5 → **1** (cost reduction; we don't need ensemble at 12 recycles)
- gpu="L40S" → **gpu="A10G"** (fleet consistency)
- Manifest-driven (reads from rescreen_manifest.tsv, not chai1 top10)
- Output to volume + per-candidate scores JSON

- [ ] **Step 1: Implement**

```python
# scripts/stage4/run_boltz2_rescreen.py
"""Tier 1B: Boltz-2 batch rescreen on Modal A10G with 12 recycles + MSA server."""
from __future__ import annotations
import json
import sys
from pathlib import Path
import modal
import pandas as pd
import yaml

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)
APP = modal.App("pdl1-stage4-boltz-rescreen")
IMAGE = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "wget")
    .pip_install("boltz==2.1.1", "biopython==1.84", "gemmi", "pyyaml", "pandas")
)
WTVOL = modal.Volume.from_name("boltz-weights", create_if_missing=True)
OUTVOL = modal.Volume.from_name("pdl1-stage4-boltz", create_if_missing=True)


@APP.function(image=IMAGE, gpu="A10G", timeout=1800, memory=32768,
              volumes={"/weights": WTVOL, "/out": OUTVOL}, retries=1)
def predict_boltz(target_id: str, query_seq: str) -> dict:
    import os, subprocess, tempfile, glob, traceback
    import gemmi
    os.environ["BOLTZ_CACHE"] = "/weights"
    outv = Path("/out")
    out_pdb = outv / f"{target_id}_rank_001.pdb"
    out_json = outv / f"{target_id}_scores.json"
    if out_pdb.exists() and out_json.exists():
        return {"target_id": target_id, "status": "cached"}
    try:
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            yaml_path = td / f"{target_id}.yaml"
            yaml.safe_dump({
                "version": 1,
                "sequences": [
                    {"protein": {"id": "A", "sequence": PD1_ECD_SEQ}},
                    {"protein": {"id": "B", "sequence": query_seq}},
                ],
            }, yaml_path.open("w"), sort_keys=False)
            out = td / "out"
            out.mkdir()
            r = subprocess.run(
                ["boltz", "predict", str(yaml_path),
                 "--use_msa_server",
                 "--out_dir", str(out),
                 "--diffusion_samples", "1",
                 "--recycling_steps", "12",
                 "--output_format", "pdb",
                 "--cache", "/weights"],
                capture_output=True, text=True, timeout=1500,
            )
            if r.returncode != 0:
                raise RuntimeError(f"boltz rc={r.returncode}\nSTDERR:\n{r.stderr[-2000:]}")
            confs = sorted((out).rglob(f"confidence_{target_id}_model_*.json"))
            if not confs:
                confs = sorted(out.rglob("confidence_*_model_*.json"))
            best = max(confs, key=lambda p: json.load(open(p)).get("confidence_score", 0))
            c = json.loads(best.read_text())
            stem = best.name.replace("confidence_", "").replace(".json", "")
            pdbs = list(best.parent.glob(f"{stem}.pdb"))
            if not pdbs:
                cifs = list(best.parent.glob(f"{stem}.cif"))
                st = gemmi.read_structure(str(cifs[0]))
                out_pdb.write_bytes(st.make_pdb_string().encode())
            else:
                out_pdb.write_bytes(pdbs[0].read_bytes())
            ab = c.get("pair_chains_iptm", {}).get("0", {}).get("1", c.get("iptm", 0))
            out_json.write_text(json.dumps({
                "target_id": target_id,
                "iptm": float(c["iptm"]),
                "ptm": float(c["ptm"]),
                "ab_iptm": float(ab),
                "complex_plddt": float(c.get("complex_plddt", 0)),
            }))
            OUTVOL.commit()
            return {"target_id": target_id, "status": "ok",
                    "iptm": float(c["iptm"])}
    except Exception:
        (outv / f"{target_id}_error.txt").write_text(traceback.format_exc())
        OUTVOL.commit()
        return {"target_id": target_id, "status": "error"}


@APP.local_entrypoint()
def main(manifest: str = "results/stage4/rescreen_manifest.tsv",
        limit: int = 0):
    df = pd.read_csv(manifest, sep="\t")
    df = df[df["sequence"].notna() & (df["sequence"] != "")]
    if limit > 0:
        df = df.head(limit)
    inputs = list(zip(df["target_id"].tolist(), df["sequence"].tolist()))
    print(f"dispatching {len(inputs)} Boltz-2 jobs (12 recycles, 1 sample)")
    ok = err = cached = 0
    for r in predict_boltz.map([i[0] for i in inputs], [i[1] for i in inputs]):
        if r["status"] == "ok": ok += 1
        elif r["status"] == "cached": cached += 1
        else: err += 1
    print(f"[DONE] ok={ok} cached={cached} err={err}")
```

- [ ] **Step 2: Smoke test on 1 candidate**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/modal run --detach \
  scripts/stage4/run_boltz2_rescreen.py --limit 1
```
Expected: dispatches, runs ~5-10 min, returns ipTM.

- [ ] **Step 3: Commit**

```bash
git add scripts/stage4/run_boltz2_rescreen.py
git commit -m "feat(stage4): Boltz-2 rescreen runner (12 recycles, MSA server, A10G)"
```

---

## Task 9: Dispatch Tier 1 — both tools, full 2013 candidates

**Files:**
- Modifies: Modal volumes `pdl1-stage4-af2` and `pdl1-stage4-boltz` (cloud-side)

- [ ] **Step 1: Sanity check Modal spending cap is set**

User confirms before this step: "Modal spending cap set to $500: yes/no". If no, halt.

- [ ] **Step 2: Dispatch AF2 batch (detached, background)**

```bash
cd /home/brook/projects/PD_1_bacteria_screening
PYTHONPATH=. nohup /home/brook/miniconda3/envs/pdl1/bin/modal run --detach \
  scripts/stage4/run_colabfold_rescreen.py \
  > results/stage4/af2_dispatch.log 2>&1 &
echo "AF2 dispatched, PID $!"
```

- [ ] **Step 3: Dispatch Boltz-2 batch (detached, background)**

```bash
PYTHONPATH=. nohup /home/brook/miniconda3/envs/pdl1/bin/modal run --detach \
  scripts/stage4/run_boltz2_rescreen.py \
  > results/stage4/boltz_dispatch.log 2>&1 &
echo "Boltz-2 dispatched, PID $!"
```

- [ ] **Step 4: Set up progress watcher (poll volume counts every 10 min)**

```bash
echo "Use this loop to monitor progress (Ctrl-C to stop watching, jobs continue):"
echo '
MODAL=/home/brook/miniconda3/envs/pdl1/bin/modal
while true; do
  af2_n=$($MODAL volume ls pdl1-stage4-af2 2>/dev/null | grep -c "_rank_001.pdb")
  bz_n=$($MODAL volume ls pdl1-stage4-boltz 2>/dev/null | grep -c "_rank_001.pdb")
  echo "$(date +%H:%M:%S) AF2=$af2_n Boltz=$bz_n (target ~2013)"
  sleep 600
done
'
```

- [ ] **Step 5: Wait for completion (expect ~24-36h wall clock)**

Modal app list confirms jobs done:
```bash
/home/brook/miniconda3/envs/pdl1/bin/modal app list | grep stage4
```
Both apps should show stopped/done.

- [ ] **Step 6: Pull results from volumes to local**

```bash
mkdir -p results/stage4/structures/af2 results/stage4/structures/boltz
MODAL=/home/brook/miniconda3/envs/pdl1/bin/modal
$MODAL volume get pdl1-stage4-af2 / results/stage4/structures/af2/ --force
$MODAL volume get pdl1-stage4-boltz / results/stage4/structures/boltz/ --force
ls results/stage4/structures/af2/*_scores.json | wc -l
ls results/stage4/structures/boltz/*_scores.json | wc -l
```
Expected: ~1800-2000 score JSONs each (allow ~5-10% AFDB 404 + occasional Modal failure).

- [ ] **Step 7: Commit dispatch logs**

```bash
git add results/stage4/af2_dispatch.log results/stage4/boltz_dispatch.log
git commit -m "run(stage4): dispatch Tier 1 AF2+Boltz on 2013 candidates"
```

---

## Task 10: Tier 2 consolidate — apply gate, produce rescreen_v2.tsv

**Files:**
- Create: `scripts/stage4/tier2_consolidate.py`
- Output: `results/stage4/rescreen_v2.tsv`

- [ ] **Step 1: Implement consolidator**

```python
# scripts/stage4/tier2_consolidate.py
"""Tier 2: merge AF2 + Boltz scores, compute interface metrics, apply gate."""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.tier2_interface import (
    interface_pd1_residues,
    spatial_overlap_with_pdl1,
    tier2_gate,
    CANONICAL_PD1_TO_PDL1,
    BROAD_PD1_TO_PDL1,
)


def load_scores(score_dir: Path) -> pd.DataFrame:
    rows = []
    for f in sorted(score_dir.glob("*_scores.json")):
        d = json.loads(f.read_text())
        rows.append(d)
    return pd.DataFrame(rows)


def main():
    af2 = load_scores(Path("results/stage4/structures/af2"))
    bz = load_scores(Path("results/stage4/structures/boltz"))
    af2 = af2.rename(columns={"iptm": "af2_iptm", "ptm": "af2_ptm",
                              "mean_plddt": "af2_mean_plddt"})
    bz = bz.rename(columns={"iptm": "boltz_iptm", "ptm": "boltz_ptm",
                            "complex_plddt": "boltz_plddt"})
    df = af2.merge(bz, on="target_id", how="outer")
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    df = df.merge(manifest[["target_id", "source"]], on="target_id", how="left")

    # Compute interface metrics on AF2 rank_001 PDBs (better quality model for Tier 2)
    af2_pdb_dir = Path("results/stage4/structures/af2")
    canon_hits, canon_list, broad_hits, spatial = [], [], [], []
    for tid in df["target_id"]:
        pdb = af2_pdb_dir / f"{tid}_rank_001.pdb"
        if not pdb.exists():
            canon_hits.append(0); canon_list.append("")
            broad_hits.append(0); spatial.append(0.0); continue
        try:
            pd1_res, _ = interface_pd1_residues(
                str(pdb), pd1_chain="A", query_chain="B",
                pd1_uniprot_offset=24, cutoff_A=4.5,
            )
            ch = sorted(set(pd1_res) & CANONICAL_PD1_TO_PDL1)
            bh = sorted(set(pd1_res) & BROAD_PD1_TO_PDL1)
            canon_hits.append(len(ch))
            canon_list.append(",".join(map(str, ch)))
            broad_hits.append(len(bh))
            try:
                so = spatial_overlap_with_pdl1(
                    pred_pdb=str(pdb), pred_pd1_chain="A", pred_query_chain="B",
                    ref_4zqk="data/refs/4ZQK_complex.pdb",
                    ref_pd1_chain="B", ref_pdl1_chain="A", cutoff_A=5.0,
                )
            except Exception:
                so = 0.0
            spatial.append(so)
        except Exception:
            canon_hits.append(0); canon_list.append("err")
            broad_hits.append(0); spatial.append(0.0)
    df["canonical_hits"] = canon_hits
    df["canonical_residues"] = canon_list
    df["broad_hits"] = broad_hits
    df["spatial_overlap_pct"] = spatial

    df["tier2_pass"] = df.apply(
        lambda r: tier2_gate({
            "af2_iptm": r.get("af2_iptm"),
            "boltz_iptm": r.get("boltz_iptm"),
            "canonical_hits": r.get("canonical_hits"),
            "spatial_overlap_pct": r.get("spatial_overlap_pct"),
        }), axis=1,
    )

    # placeholders for Tier 3 / BLAST (filled in later tasks)
    df["af3_iptm"] = pd.NA
    df["tier3_pass"] = pd.NA
    df["blast_organism"] = pd.NA
    df["blast_domain"] = pd.NA
    df["blast_pident"] = pd.NA
    df["curated_keep"] = df["tier2_pass"]

    df = df.sort_values(["tier2_pass", "af2_iptm", "boltz_iptm"],
                        ascending=[False, False, False])
    out = Path("results/stage4/rescreen_v2.tsv")
    df.to_csv(out, sep="\t", index=False)
    print(f"[OK] {len(df)} rows -> {out}")
    print(f"Tier 2 pass: {df['tier2_pass'].sum()} / {len(df)}")
    print("\nTop 10 by AF2 ipTM:")
    print(df.head(10)[["target_id", "source", "af2_iptm", "boltz_iptm",
                       "canonical_hits", "spatial_overlap_pct", "tier2_pass"]].to_string())


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Run consolidator**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/tier2_consolidate.py
```
Expected: ~2000 rows, Tier 2 pass count 5-50 (hard to predict, but >0).

- [ ] **Step 3: Spot-check controls**

```bash
grep -E "A0A7W6HUA9|A0A316RCM8|MGYP000942814824" results/stage4/rescreen_v2.tsv \
  | awk -F'\t' '{print $1, "tier2=", $NF}'
```
Expected: A0A7W6HUA9_ctrl `tier2_pass=True`; A0A316RCM8 `tier2_pass=False`; existing strong binders mostly True.

- [ ] **Step 4: Commit**

```bash
git add scripts/stage4/tier2_consolidate.py results/stage4/rescreen_v2.tsv
git commit -m "feat(stage4): tier2 consolidate AF2+Boltz, apply gate, produce rescreen_v2.tsv"
```

---

## Task 11: Validate controls

**Files:**
- Create: `scripts/stage4/validate_controls.py`
- Output: console report; appendable rows to decision log later

- [ ] **Step 1: Implement validator**

```python
# scripts/stage4/validate_controls.py
"""Confirm positive controls (existing 7 strong binders + A0A7W6HUA9) pass Tier 2,
and the negative control (A0A316RCM8) fails."""
import pandas as pd

df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")

pos = manifest[manifest["source"] == "control_positive"]["target_id"].tolist()
neg = manifest[manifest["source"] == "control_negative"]["target_id"].tolist()

print("=== POSITIVE controls ===")
n_pos = n_pos_pass = 0
for t in pos:
    row = df[df["target_id"] == t]
    if not len(row):
        print(f"  {t}: MISSING"); continue
    p = bool(row.iloc[0]["tier2_pass"])
    n_pos += 1; n_pos_pass += p
    print(f"  {t}: af2={row.iloc[0]['af2_iptm']:.2f} bz={row.iloc[0]['boltz_iptm']:.2f} "
          f"canon={int(row.iloc[0]['canonical_hits'])} spatial={row.iloc[0]['spatial_overlap_pct']:.0f}% "
          f"pass={p}")

print(f"\n=== NEGATIVE controls ===")
n_neg = n_neg_fail = 0
for t in neg:
    row = df[df["target_id"] == t]
    if not len(row):
        print(f"  {t}: MISSING"); continue
    p = bool(row.iloc[0]["tier2_pass"])
    n_neg += 1; n_neg_fail += (not p)
    print(f"  {t}: af2={row.iloc[0]['af2_iptm']:.2f} bz={row.iloc[0]['boltz_iptm']:.2f} "
          f"canon={int(row.iloc[0]['canonical_hits'])} spatial={row.iloc[0]['spatial_overlap_pct']:.0f}% "
          f"pass={p}")

print(f"\nPositive reproducibility: {n_pos_pass}/{n_pos} (success criterion: ≥7/8)")
print(f"Negative rejection:       {n_neg_fail}/{n_neg} (should be ≥1/1)")
assert n_pos_pass >= 7, f"FAIL: only {n_pos_pass}/8 positives reproduced — pipeline issue, do not proceed to Tier 3"
print("\n[OK] Controls validated.")
```

- [ ] **Step 2: Run validator**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/validate_controls.py
```
Expected: prints control table, asserts ≥7/8 positives passed.

If assertion fails: STOP. Investigate before Tier 3. The whole pipeline output is suspect.

- [ ] **Step 3: Commit**

```bash
git add scripts/stage4/validate_controls.py
git commit -m "feat(stage4): control validation script (≥7/8 positives must pass Tier 2)"
```

---

## Task 12: Prepare AF3 web batch for Tier 3

**Files:**
- Create: `scripts/stage4/prepare_af3_tier3.py`
- Output: `results/stage4/tier3_af3/_batch_tier3.json` + `_PRIORITY.md`

- [ ] **Step 1: Implement preparer**

```python
# scripts/stage4/prepare_af3_tier3.py
"""Generate AF3 web batch JSON for Tier 2-passing candidates."""
import json
from pathlib import Path
import pandas as pd

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)


def main():
    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    seqs = dict(zip(manifest["target_id"], manifest["sequence"]))
    passing = df[df["tier2_pass"] == True].sort_values(
        ["canonical_hits", "spatial_overlap_pct", "af2_iptm"],
        ascending=[False, False, False],
    )
    # cap at 30 (AF3 daily quota)
    passing = passing.head(30)
    out_dir = Path("results/stage4/tier3_af3")
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for _, r in passing.iterrows():
        tid = r["target_id"]
        seq = seqs.get(tid)
        if not seq or pd.isna(seq):
            continue
        # safe job name
        name = "Rescreen_" + str(tid).replace("-", "_").replace(".", "_")[:60]
        jobs.append({
            "name": name,
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": PD1_ECD_SEQ, "count": 1}},
                {"proteinChain": {"sequence": seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })
    (out_dir / "_batch_tier3.json").write_text(json.dumps(jobs, indent=2))
    priority = ["# Tier 3 AF3 Priority\n",
                f"Filter: tier2_pass=True. {len(jobs)} candidates (cap 30).",
                "Upload `_batch_tier3.json` to https://alphafoldserver.com.\n",
                "| # | target_id | source | AF2 ipTM | Boltz ipTM | canon | spatial |",
                "|---|---|---|---|---|---|---|"]
    for i, (_, r) in enumerate(passing.iterrows(), 1):
        priority.append(f"| {i} | {r['target_id']} | {r['source']} | "
                        f"{r['af2_iptm']:.2f} | {r['boltz_iptm']:.2f} | "
                        f"{int(r['canonical_hits'])} | {r['spatial_overlap_pct']:.0f}% |")
    (out_dir / "_PRIORITY.md").write_text("\n".join(priority))
    print(f"[OK] {len(jobs)} jobs in {out_dir/'_batch_tier3.json'}")
    print(f"     priority list: {out_dir/'_PRIORITY.md'}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Run**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/prepare_af3_tier3.py
```

- [ ] **Step 3: Copy batch JSON to user's Downloads for upload**

```bash
cp results/stage4/tier3_af3/_batch_tier3.json /mnt/c/Users/30766/Downloads/
echo "→ C:\\Users\\30766\\Downloads\\_batch_tier3.json — upload to alphafoldserver.com"
```

User-side action: upload to alphafoldserver.com → New job → Continue from JSON → wait for runs → download all ZIPs → place in `results/stage4/tier3_af3/downloads/` (or Windows Downloads, plan auto-copies).

- [ ] **Step 4: Commit**

```bash
git add scripts/stage4/prepare_af3_tier3.py results/stage4/tier3_af3/_batch_tier3.json results/stage4/tier3_af3/_PRIORITY.md
git commit -m "feat(stage4): prepare AF3 Tier 3 web batch from Tier 2 passes"
```

---

## Task 13: Integrate AF3 results (after user uploads/downloads)

**Files:**
- Create: `scripts/stage4/integrate_af3_results.py`
- Modifies: `results/stage4/rescreen_v2.tsv` (fills `af3_iptm`, `tier3_pass`)

- [ ] **Step 1: Implement integrator**

```python
# scripts/stage4/integrate_af3_results.py
"""Parse AF3 web result ZIPs and merge AF3 ipTM into rescreen_v2.tsv."""
import json
import re
import zipfile
from pathlib import Path
import pandas as pd

WIN_DOWNLOADS = Path("/mnt/c/Users/30766/Downloads")
LOCAL_DL = Path("results/stage4/tier3_af3/downloads")


def find_zips() -> list[Path]:
    zs = list(LOCAL_DL.glob("*.zip"))
    if not zs:
        zs = list(WIN_DOWNLOADS.glob("Rescreen_*.zip")) + list(WIN_DOWNLOADS.glob("fold_*.zip"))
    return zs


def extract_iptm(zip_path: Path) -> tuple[str, float]:
    """Extract job name + ipTM from an AF3 ZIP."""
    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
        # AF3 outputs a summary_confidences.json
        sc = [n for n in names if "summary_confidences" in n.lower() and n.endswith(".json")]
        if not sc:
            sc = [n for n in names if n.endswith("summary.json") or "confidences" in n.lower()]
        if not sc:
            raise FileNotFoundError(f"no AF3 summary in {zip_path}")
        with zf.open(sc[0]) as f:
            d = json.load(f)
        # AF3 fields: iptm, ptm
        iptm = float(d.get("iptm", 0))
    # job name from filename: e.g. Rescreen_AF_A0A7W6HUA9_F1_model_v6.zip → target=AF-A0A7W6HUA9-F1-model_v6
    stem = zip_path.stem.replace("Rescreen_", "")
    return stem, iptm


def main():
    LOCAL_DL.mkdir(parents=True, exist_ok=True)
    zips = find_zips()
    print(f"found {len(zips)} AF3 ZIPs")
    results = {}
    for z in zips:
        try:
            name, iptm = extract_iptm(z)
            # restore - from _ where pattern matches AFDB IDs (AF_X_F1_model_vN -> AF-X-F1-model-vN)
            # heuristic: try a few normalizations
            candidates_id = [name,
                             name.replace("_", "-"),
                             re.sub(r"AF_", "AF-", name).replace("_F1_", "-F1-")
                                 .replace("_model_", "-model-")]
            results[name] = (iptm, candidates_id)
            print(f"  {z.name}: ipTM={iptm:.3f}")
        except Exception as e:
            print(f"  ERR {z.name}: {e}")
    if not results:
        print("no results parsed; did user upload+download yet?")
        return

    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    for name, (iptm, cand_ids) in results.items():
        for cid in cand_ids:
            mask = df["target_id"] == cid
            if mask.sum() == 1:
                df.loc[mask, "af3_iptm"] = iptm
                df.loc[mask, "tier3_pass"] = iptm >= 0.6
                break
        else:
            print(f"  WARN: could not map {name} to a target_id")
    df["curated_keep"] = df["tier2_pass"] & (df["tier3_pass"].fillna(False))
    df.to_csv("results/stage4/rescreen_v2.tsv", sep="\t", index=False)
    n3 = df["tier3_pass"].fillna(False).sum()
    n_curated = df["curated_keep"].sum()
    print(f"\n[OK] AF3-confirmed: {n3} / {len(results)} ZIPs parsed")
    print(f"     Final curated_keep: {n_curated}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Wait for user to finish AF3 web run**

User signal: "AF3 done, ZIPs in Downloads."

- [ ] **Step 3: Auto-copy ZIPs from Windows Downloads**

```bash
mkdir -p results/stage4/tier3_af3/downloads
cp /mnt/c/Users/30766/Downloads/Rescreen_*.zip results/stage4/tier3_af3/downloads/ 2>/dev/null \
  || cp /mnt/c/Users/30766/Downloads/fold_*.zip results/stage4/tier3_af3/downloads/ 2>/dev/null
ls results/stage4/tier3_af3/downloads/ | wc -l
```

- [ ] **Step 4: Run integrator**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/integrate_af3_results.py
```
Expected: updates rescreen_v2.tsv with af3_iptm + tier3_pass + curated_keep columns.

- [ ] **Step 5: Commit**

```bash
git add scripts/stage4/integrate_af3_results.py results/stage4/tier3_af3/ results/stage4/rescreen_v2.tsv
git commit -m "feat(stage4): integrate Tier 3 AF3 web results"
```

---

## Task 14: BLAST verification for new (non-control) Tier 2 hits

**Files:**
- Modifies: `results/stage4/rescreen_v2.tsv` (fills blast_organism, blast_domain, blast_pident)

Reuse `scripts/stage3/blast_via_modal.py`. Build a FASTA of new Tier 2 passes that aren't already in cross_validation.tsv (those already BLASTed).

- [ ] **Step 1: Build FASTA of new hits to BLAST**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python - <<'PY'
import pandas as pd
df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
existing_cv = pd.read_csv("results/stage3/cross_validation.tsv", sep="\t")
already = set(existing_cv["target_id"])
new = df[(df["tier2_pass"] == True)
         & (~df["target_id"].isin(already))
         & (~df["source"].isin(["control_positive", "control_negative"]))]
seqs = dict(zip(manifest["target_id"], manifest["sequence"]))
lines = []
for _, r in new.iterrows():
    s = seqs.get(r["target_id"])
    if s and not pd.isna(s):
        lines.append(f">{r['target_id']}")
        lines.append(s)
open("results/stage4/tier3_af3/blast_input.fasta", "w").write("\n".join(lines)+"\n")
print(f"wrote {len(new)} new candidate sequences to BLAST")
PY
```

- [ ] **Step 2: Dispatch BLAST via Modal**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/modal run scripts/stage3/blast_via_modal.py \
  --fasta results/stage4/tier3_af3/blast_input.fasta \
  --top-n 100 \
  --out-dir results/stage4/blast
```

- [ ] **Step 3: Parse BLAST results into rescreen_v2.tsv**

```python
# scripts/stage4/integrate_blast.py
"""Parse BLAST XMLs and fill blast columns in rescreen_v2.tsv."""
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

ns = {"e": "http://www.ebi.ac.uk/schema"}
EUK = {"oyster", "coral", "copepod", "crassostrea", "tigriopus", "desmophyllum",
       "drosophila", "danio", "mus musculus", "homo sapiens", "fungal", "plant"}


def parse_xml(path: Path) -> dict:
    root = ET.parse(path).getroot()
    hits = root.findall(".//e:hit", ns)
    if not hits:
        return {"organism": "no_hit", "domain": "unknown", "pident": 0.0}
    top = hits[0]
    desc = (top.get("description") or "").lower()
    organism = ""
    if "Tax=" in (top.get("description") or ""):
        organism = (top.get("description") or "").split("Tax=")[1].split("TaxID=")[0].strip()
    domain = "Eukaryota" if any(e in desc for e in EUK) else "Bacteria"
    id_el = top.find(".//e:identity", ns)
    pident = float(id_el.text) if id_el is not None else 0.0
    return {"organism": organism, "domain": domain, "pident": pident}


def main():
    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    for xml in Path("results/stage4/blast").glob("*.xml"):
        tid = xml.stem
        parsed = parse_xml(xml)
        m = df["target_id"] == tid
        if m.any():
            df.loc[m, "blast_organism"] = parsed["organism"]
            df.loc[m, "blast_domain"] = parsed["domain"]
            df.loc[m, "blast_pident"] = parsed["pident"]
    # mark eukaryotic contam → curated_keep=False
    euk_mask = df["blast_domain"] == "Eukaryota"
    df.loc[euk_mask, "curated_keep"] = False
    df.to_csv("results/stage4/rescreen_v2.tsv", sep="\t", index=False)
    n_euk = euk_mask.sum()
    print(f"flagged {n_euk} eukaryotic contaminants")


if __name__ == "__main__":
    main()
```

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python scripts/stage4/integrate_blast.py
```

- [ ] **Step 4: Commit**

```bash
git add scripts/stage4/integrate_blast.py results/stage4/blast/ results/stage4/tier3_af3/blast_input.fasta results/stage4/rescreen_v2.tsv
git commit -m "feat(stage4): BLAST verification of new Tier 2 hits, flag eukaryotic contam"
```

---

## Task 15: Final decision-log update and summary

**Files:**
- Modifies: `CLAUDE.md` (decision log entry)

- [ ] **Step 1: Generate summary statistics**

```bash
PYTHONPATH=. /home/brook/miniconda3/envs/pdl1/bin/python - <<'PY'
import pandas as pd
df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
print(f"Total candidates rescreened: {len(df)}")
print(f"Tier 2 pass: {df['tier2_pass'].sum()}")
print(f"Tier 3 (AF3) pass: {df['tier3_pass'].fillna(False).sum()}")
print(f"BLAST-confirmed bacterial: {(df['blast_domain']=='Bacteria').sum()}")
print(f"Final curated_keep: {df['curated_keep'].sum()}")
print(f"\nNew candidates discovered (not in cross_validation.tsv):")
cv = pd.read_csv("results/stage3/cross_validation.tsv", sep="\t")
new = df[df['curated_keep']==True][~df['target_id'].isin(set(cv['target_id']))]
print(new[['target_id','source','af2_iptm','boltz_iptm','af3_iptm','canonical_hits','blast_organism']].to_string())
PY
```

- [ ] **Step 2: Append decision-log entry**

Open `CLAUDE.md`, append a new entry to the decision log section. Template:

```markdown
- [YYYY-MM-DD] Stage 3 rescreen completed (spec: docs/superpowers/specs/2026-06-01-stage3-rescreen-design.md, plan: docs/superpowers/plans/2026-06-01-stage3-rescreen.md).
  1. Scope: 2013 candidates (123 AFDB strict + 18 mgnify_unknown + 1872 AFDB stage1-lost + 8 positive controls + 1 negative control).
  2. Tools: AF2-Multimer (ColabFold) + Boltz-2, both MSA + 12 recycles on Modal A10G. Tier 3: AF3 web on Tier-2 passes.
  3. Results: Tier 2 pass N, Tier 3 pass M, curated_keep K, new candidates not in prior cross_validation: <list>.
  4. Cost actual: $X (Modal billing). Wall clock: D days.
  5. Validation: positives reproduced p/8, negative rejected (yes/no).
  6. Outputs: results/stage4/rescreen_v2.tsv (final), structures/{af2,boltz}/rank_001/.
  7. Stage 4 final 10 selection: <to be done>, applying CLAUDE.md diversity criteria on (cross_validation curated_keep) ∪ (rescreen_v2 curated_keep).
```

Manually fill in the actual numbers from Step 1.

- [ ] **Step 3: Commit**

```bash
git add CLAUDE.md
git commit -m "docs(stage4): decision log entry for rescreen results"
```

---

## Self-review checklist

After plan completion, verify:

- [ ] Each spec section has at least one task covering it:
  - Spec §2 Scope → Task 2
  - Spec §3 Architecture → Tasks 7, 8, 10, 12, 13
  - Spec §4.1 Tier 1 → Tasks 7, 8, 9
  - Spec §4.2 Tier 2 gate → Tasks 4, 5, 6, 10
  - Spec §4.3 Tier 3 → Tasks 12, 13
  - Spec §5 Output schema → Task 10 (rescreen_v2.tsv schema)
  - Spec §6 Infrastructure & cost → Task 1 (spending cap), Task 9 (dispatch)
  - Spec §7.1 Positive controls → Task 2 (manifest), Task 11 (validate)
  - Spec §7.2 Negative control → Task 2, Task 11
  - Spec §7.3 Risks: all mitigations represented in respective tasks
  - Spec §8 Success criteria → Task 11 (controls) + Task 15 (final report)

- [ ] No "TBD", "TODO", placeholder text in tasks
- [ ] Function signatures consistent: `interface_pd1_residues`, `spatial_overlap_with_pdl1`, `tier2_gate` referenced same way in test, source, and consolidator
- [ ] Modal Volume names consistent: `pdl1-stage4-af2`, `pdl1-stage4-boltz`
- [ ] All commit messages have prefix indicating stage (`feat(stage4):` / `docs(stage4):` / `chore(stage4):`)
