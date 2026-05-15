# Stage 2 Structural Precision Screening Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Filter 3940 Stage 1 candidates to 50–200 high-confidence PD-L1 structural mimics using local Foldseek 3-strategy full-intersection + TM-align precise re-scoring + MMseqs2 human homology filter + UHGG gut-source confirmation.

**Architecture:** Sequential 8-module pipeline driven by an orchestrator. WSL2 hosts Linux binaries (Foldseek, TM-align, MMseqs2). A shared `wsl_utils.py` handles subprocess wrapping and Windows↔WSL path translation. All intermediate files are preserved for auditability.

**Tech Stack:** Python 3.13, pandas 3.x, requests, pytest, WSL2 Ubuntu 22.04, Foldseek (latest), TM-align binary, MMseqs2

---

## ⚠️ PREREQUISITE (Manual — must complete before Task 1)

WSL2 is not installed on this machine. Run the following in PowerShell **as Administrator**, then restart:

```powershell
wsl --install -d Ubuntu-22.04
```

After restart, open Ubuntu terminal and install tools:

```bash
# Foldseek
wget -q https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz
tar -xzf foldseek-linux-avx2.tar.gz
sudo mv foldseek/bin/foldseek /usr/local/bin/

# TM-align (static binary)
wget -q https://zhanggroup.org/TM-align/TMalign_cpp.gz
gunzip TMalign_cpp.gz && mv TMalign_cpp TMalign
chmod +x TMalign && sudo mv TMalign /usr/local/bin/

# MMseqs2
wget -q https://mmseqs.com/latest/mmseqs-linux-avx2.tar.gz
tar -xzf mmseqs-linux-avx2.tar.gz
sudo mv mmseqs/bin/mmseqs /usr/local/bin/

# Verify
foldseek version && TMalign --version && mmseqs version
```

**Verify WSL from PowerShell before continuing:**
```powershell
wsl -e foldseek version
wsl -e TMalign --version
wsl -e mmseqs version
```

---

## File Map

| File | Action | Responsibility |
|---|---|---|
| `config.yaml` | Modify | Add `stage2:` thresholds section |
| `scripts/utils/wsl_utils.py` | Create | WSL subprocess wrapper + path conversion |
| `scripts/stage2/__init__.py` | Create | Package marker |
| `scripts/stage2/download_structures.py` | Create | Download AFDB + MGnify PDB files |
| `scripts/stage2/build_foldseek_db.py` | Create | Build Foldseek DB from PDB directory via WSL |
| `scripts/stage2/run_foldseek_3strategy.py` | Create | 3-strategy search + 3-of-3 intersection |
| `scripts/stage2/run_tmalign.py` | Create | TM-align batch precise scoring |
| `scripts/stage2/filter_human_homology.py` | Create | Sequence extraction + MMseqs2 human filter |
| `scripts/stage2/filter_uhgg.py` | Create | UHGG MMseqs2 gut confirmation for MGnify |
| `scripts/stage2/merge_stage2_pool.py` | Create | Merge all results → stage2_pool.tsv |
| `scripts/stage2/run_stage2_pipeline.py` | Create | Orchestrator: runs all 8 steps in order |
| `tests/test_wsl_utils.py` | Create | Tests for path conversion + wsl_run mock |
| `tests/test_download_structures.py` | Create | Tests for ID parsing + download logic |
| `tests/test_run_foldseek_3strategy.py` | Create | Tests for TSV parsing + intersection logic |
| `tests/test_run_tmalign.py` | Create | Tests for TM-align output parsing |
| `tests/test_filter_human_homology.py` | Create | Tests for SEQRES extraction + homology labelling |
| `tests/test_merge_stage2_pool.py` | Create | Tests for final merge schema + filters |
| `tests/fixtures/` | Modify | Add Stage 2 fixture files |

---

## Task 1: config.yaml stage2 section

**Files:**
- Modify: `config.yaml`

- [ ] **Step 1: Add stage2 block to config.yaml**

Open `config.yaml` and append after the `stage1:` block:

```yaml
stage2:
  foldseek_prob_min: 0.5          # min Foldseek prob for each of 3 strategies
  tmalign_min: 0.5                # min TM-score (max of both normalizations) vs PDL1_full
  intersection_mode: "3of3"       # all three strategies must pass
  uhgg_identity_min: 90.0         # % identity for UHGG gut confirmation
  uhgg_coverage_min: 80.0         # % query coverage for UHGG gut confirmation
  structures_dir: "data/structures"
  foldseek_db_dir: "results/stage2/foldseek_db"
  foldseek_hits_dir: "results/stage2/foldseek_hits"
  tmalign_dir: "results/stage2/tmalign"
  homology_dir: "results/stage2/homology"
  uhgg_dir: "results/stage2/uhgg"
  stage2_pool: "results/stage2/stage2_pool.tsv"
  download_failures: "results/stage2/download_failures.tsv"
  human_proteome_fasta: "data/dbs/human_proteome.fasta"
  uhgg_proteins_fasta: "data/dbs/uhgg_proteins.fasta"
  stage2_pool_schema:
    - target_id
    - source_db
    - tm_score_full
    - tm_score_igv
    - fs_prob_full
    - fs_prob_igv
    - fs_prob_interface
    - seq_identity
    - aln_length
    - organism
    - phylum
    - gut_confirmed
    - human_homology
    - notes
```

- [ ] **Step 2: Verify config loads cleanly**

```powershell
.venv\Scripts\python.exe -c "import yaml; c=yaml.safe_load(open('config.yaml')); print(c['stage2']['foldseek_prob_min'])"
```

Expected output: `0.5`

- [ ] **Step 3: Commit**

```bash
git add config.yaml
git commit -m "feat(stage2): add stage2 thresholds to config.yaml"
```

---

## Task 2: wsl_utils.py

**Files:**
- Create: `scripts/utils/wsl_utils.py`
- Create: `tests/test_wsl_utils.py`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_wsl_utils.py`:

```python
import subprocess
from pathlib import Path
import pytest
from scripts.utils.wsl_utils import to_wsl_path, wsl_run, check_wsl_tools


def test_to_wsl_path_basic():
    p = Path("D:/Desktop/foo/bar.pdb")
    assert to_wsl_path(p) == "/mnt/d/Desktop/foo/bar.pdb"


def test_to_wsl_path_lowercase_drive():
    p = Path("C:/Users/test/file.txt")
    assert to_wsl_path(p) == "/mnt/c/Users/test/file.txt"


def test_wsl_run_calls_wsl(monkeypatch):
    calls = []
    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        import subprocess
        return subprocess.CompletedProcess(cmd, 0, b"ok", b"")
    monkeypatch.setattr("subprocess.run", fake_run)
    wsl_run(["echo", "hello"])
    assert calls[0] == ["wsl", "-e", "echo", "hello"]


def test_check_wsl_tools_raises_if_missing(monkeypatch):
    def fake_run(cmd, **kwargs):
        import subprocess
        return subprocess.CompletedProcess(cmd, 1, b"", b"not found")
    monkeypatch.setattr("subprocess.run", fake_run)
    with pytest.raises(RuntimeError, match="foldseek"):
        check_wsl_tools()
```

- [ ] **Step 2: Run test to verify it fails**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_wsl_utils.py -v
```

Expected: FAIL with `ModuleNotFoundError: No module named 'scripts.utils.wsl_utils'`

- [ ] **Step 3: Implement wsl_utils.py**

Create `scripts/utils/wsl_utils.py`:

```python
"""WSL2 subprocess wrapper and Windows↔WSL path utilities."""
from __future__ import annotations
import subprocess
from pathlib import Path


def to_wsl_path(windows_path: Path | str) -> str:
    """Convert Windows path (D:\\foo\\bar) to WSL path (/mnt/d/foo/bar)."""
    p = Path(windows_path).resolve()
    drive = p.drive.rstrip(":").lower()
    rest = p.relative_to(p.anchor).as_posix()
    return f"/mnt/{drive}/{rest}"


def wsl_run(
    cmd: list[str],
    *,
    check: bool = True,
    capture_output: bool = False,
    timeout: int | None = None,
    **kwargs,
) -> subprocess.CompletedProcess:
    """Run a command inside WSL2 via `wsl -e`."""
    return subprocess.run(
        ["wsl", "-e"] + cmd,
        check=check,
        capture_output=capture_output,
        timeout=timeout,
        **kwargs,
    )


def check_wsl_tools(tools: list[str] | None = None) -> None:
    """Raise RuntimeError if WSL or any required tool is missing."""
    if tools is None:
        tools = ["foldseek", "TMalign", "mmseqs"]
    for tool in tools:
        result = subprocess.run(
            ["wsl", "-e", "which", tool],
            capture_output=True,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"{tool} not found in WSL. Install it first.\n"
                "See PREREQUISITE section of the Stage 2 implementation plan."
            )
```

- [ ] **Step 4: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_wsl_utils.py -v
```

Expected: 4 PASSED

- [ ] **Step 5: Commit**

```bash
git add scripts/utils/wsl_utils.py tests/test_wsl_utils.py
git commit -m "feat(stage2): wsl_utils - WSL subprocess wrapper + path conversion"
```

---

## Task 3: download_structures.py

**Files:**
- Create: `scripts/stage2/__init__.py`
- Create: `scripts/stage2/download_structures.py`
- Create: `tests/test_download_structures.py`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_download_structures.py`:

```python
import pytest
from pathlib import Path
from scripts.stage2.download_structures import (
    afdb_url_from_target,
    mgyp_id_from_target,
    parse_target_ids,
)


def test_afdb_url_from_target():
    url = afdb_url_from_target("AF-A0A011PNG3-F1-model_v6")
    assert url == "https://alphafold.ebi.ac.uk/files/AF-A0A011PNG3-F1-model_v6.pdb"


def test_afdb_url_handles_no_model_suffix():
    url = afdb_url_from_target("AF-Q9NZQ7-F1")
    assert url == "https://alphafold.ebi.ac.uk/files/AF-Q9NZQ7-F1.pdb"


def test_mgyp_id_from_target_strips_extension():
    assert mgyp_id_from_target("MGYP000963693850.pdb.gz") == "MGYP000963693850"
    assert mgyp_id_from_target("MGYP000963693850") == "MGYP000963693850"


def test_parse_target_ids_splits_by_source(tmp_path):
    tsv = tmp_path / "pool.tsv"
    tsv.write_text(
        "target_id\tsource_db\n"
        "AF-A0A011PNG3-F1-model_v6\tAFDB\n"
        "MGYP000963693850.pdb.gz\tMGnify\n"
    )
    afdb, mgnify = parse_target_ids(tsv)
    assert "AF-A0A011PNG3-F1-model_v6" in afdb
    assert "MGYP000963693850.pdb.gz" in mgnify


def test_download_afdb_skips_existing(tmp_path, monkeypatch):
    from scripts.stage2.download_structures import download_afdb_structure
    out = tmp_path / "AF-A0A011PNG3-F1-model_v6.pdb"
    out.write_text("ATOM  ...")   # pre-existing file
    calls = []
    monkeypatch.setattr("requests.get", lambda *a, **k: calls.append(1))
    result = download_afdb_structure("AF-A0A011PNG3-F1-model_v6", tmp_path)
    assert result == out
    assert len(calls) == 0   # no network call


def test_download_afdb_404_returns_none(tmp_path, monkeypatch):
    from scripts.stage2.download_structures import download_afdb_structure
    import requests
    class FakeResp:
        status_code = 404
        def raise_for_status(self): pass
    monkeypatch.setattr("requests.get", lambda *a, **k: FakeResp())
    result = download_afdb_structure("AF-MISSING-F1", tmp_path)
    assert result is None
```

- [ ] **Step 2: Run to verify failure**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_download_structures.py -v
```

Expected: FAIL with `ModuleNotFoundError`

- [ ] **Step 3: Create package marker**

Create `scripts/stage2/__init__.py` (empty).

- [ ] **Step 4: Implement download_structures.py**

Create `scripts/stage2/download_structures.py`:

```python
"""Download AFDB and MGnify ESM Atlas PDB structures for Stage 1 candidates."""
from __future__ import annotations
import argparse
import sys
import time
from pathlib import Path

import pandas as pd
import requests
import yaml

AFDB_BASE = "https://alphafold.ebi.ac.uk/files/{target_id}.pdb"
MGNIFY_BASE = "https://api.esmatlas.com/fetchPredictedStructure/{mgyp_id}"


def afdb_url_from_target(target_id: str) -> str:
    return AFDB_BASE.format(target_id=target_id)


def mgyp_id_from_target(target_id: str) -> str:
    return target_id.replace(".pdb.gz", "").replace(".pdb", "")


def parse_target_ids(pool_tsv: Path) -> tuple[list[str], list[str]]:
    df = pd.read_csv(pool_tsv, sep="\t")
    afdb = df[df["source_db"] == "AFDB"]["target_id"].tolist()
    mgnify = df[df["source_db"] == "MGnify"]["target_id"].tolist()
    return afdb, mgnify


def _fetch(url: str, timeout: int = 60, retries: int = 5) -> bytes | None:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r.content
        except (requests.exceptions.ConnectionError, requests.exceptions.Timeout) as e:
            last_exc = e
            time.sleep(min(2 ** attempt, 30))
    raise last_exc  # type: ignore[misc]


def download_afdb_structure(target_id: str, out_dir: Path) -> Path | None:
    out_path = out_dir / f"{target_id}.pdb"
    if out_path.exists():
        return out_path
    content = _fetch(afdb_url_from_target(target_id))
    if content is None:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(content)
    return out_path


def download_mgnify_structure(target_id: str, out_dir: Path) -> Path | None:
    mgyp_id = mgyp_id_from_target(target_id)
    out_path = out_dir / f"{mgyp_id}.pdb"
    if out_path.exists():
        return out_path
    content = _fetch(MGNIFY_BASE.format(mgyp_id=mgyp_id))
    if content is None:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(content)
    return out_path


def main(pool_tsv: Path, structures_dir: Path, failures_tsv: Path) -> dict:
    afdb_ids, mgnify_ids = parse_target_ids(pool_tsv)
    afdb_dir = structures_dir / "afdb"
    mgnify_dir = structures_dir / "mgnify"
    failures = []
    ok_count = 0

    print(f"Downloading {len(afdb_ids)} AFDB structures...")
    for tid in afdb_ids:
        path = download_afdb_structure(tid, afdb_dir)
        if path is None:
            failures.append({"target_id": tid, "source_db": "AFDB", "reason": "404"})
            print(f"  404: {tid}")
        else:
            ok_count += 1
        time.sleep(0.05)

    print(f"Downloading {len(mgnify_ids)} MGnify structures...")
    for tid in mgnify_ids:
        path = download_mgnify_structure(tid, mgnify_dir)
        if path is None:
            failures.append({"target_id": tid, "source_db": "MGnify", "reason": "404"})
            print(f"  404: {tid}")
        else:
            ok_count += 1
        time.sleep(0.05)

    if failures:
        failures_tsv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(failures).to_csv(failures_tsv, sep="\t", index=False)
        print(f"Download failures ({len(failures)}): {failures_tsv}")

    print(f"Done. {ok_count} structures downloaded, {len(failures)} failed.")
    return {"ok": ok_count, "failed": len(failures)}


if __name__ == "__main__":
    if __package__ is None or __package__ == "":
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())["stage2"]
    main(
        pool_tsv=Path("results/stage1_online/candidate_pool.tsv"),
        structures_dir=Path(cfg["structures_dir"]),
        failures_tsv=Path(cfg["download_failures"]),
    )
```

- [ ] **Step 5: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_download_structures.py -v
```

Expected: 6 PASSED

- [ ] **Step 6: Commit**

```bash
git add scripts/stage2/__init__.py scripts/stage2/download_structures.py tests/test_download_structures.py
git commit -m "feat(stage2): download_structures - AFDB + MGnify PDB download with retry"
```

---

## Task 4: build_foldseek_db.py

**Files:**
- Create: `scripts/stage2/build_foldseek_db.py`

No dedicated test file — this is a thin WSL subprocess wrapper; tested via monkeypatch in integration.

- [ ] **Step 1: Implement build_foldseek_db.py**

Create `scripts/stage2/build_foldseek_db.py`:

```python
"""Build a local Foldseek database from downloaded PDB structure files."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run


def build_db(structures_dir: Path, db_dir: Path, threads: int = 16) -> Path:
    """Run `foldseek createdb` on all PDB files in structures_dir.

    Returns path to the database prefix (e.g., db_dir/candidates_db).
    """
    check_wsl_tools(["foldseek"])
    db_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = db_dir / "candidates_db"
    wsl_run([
        "foldseek", "createdb",
        to_wsl_path(structures_dir),
        to_wsl_path(db_prefix),
        "--threads", str(threads),
    ])
    print(f"Foldseek DB built: {db_prefix}")
    return db_prefix


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())["stage2"]
    build_db(
        structures_dir=Path(cfg["structures_dir"]),
        db_dir=Path(cfg["foldseek_db_dir"]),
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Verify import works**

```powershell
.venv\Scripts\python.exe -c "from scripts.stage2.build_foldseek_db import build_db; print('ok')"
```

Expected: `ok`

- [ ] **Step 3: Commit**

```bash
git add scripts/stage2/build_foldseek_db.py
git commit -m "feat(stage2): build_foldseek_db - createdb wrapper for WSL Foldseek"
```

---

## Task 5: run_foldseek_3strategy.py

**Files:**
- Create: `scripts/stage2/run_foldseek_3strategy.py`
- Create: `tests/test_run_foldseek_3strategy.py`
- Create: `tests/fixtures/hits_full.tsv`, `tests/fixtures/hits_IgV.tsv`, `tests/fixtures/hits_interface.tsv`

- [ ] **Step 1: Create fixture TSV files**

Create `tests/fixtures/hits_full.tsv`:
```
query	target	prob	fident	alnlen	evalue
PDL1_full	AF-A0A011PNG3-F1-model_v6	0.82	12.5	110	0.001
PDL1_full	AF-B0B022-F1-model_v6	0.61	9.1	95	0.01
PDL1_full	MGYP000963693850	0.55	8.0	88	0.05
PDL1_full	AF-C0C033-F1-model_v6	0.30	5.0	60	1.0
```

Create `tests/fixtures/hits_IgV.tsv`:
```
query	target	prob	fident	alnlen	evalue
PDL1_IgV	AF-A0A011PNG3-F1-model_v6	0.78	11.0	99	0.002
PDL1_IgV	AF-B0B022-F1-model_v6	0.59	8.5	90	0.02
PDL1_IgV	MGYP000963693850	0.48	7.5	85	0.08
PDL1_IgV	AF-D0D044-F1-model_v6	0.70	10.0	100	0.005
```

Create `tests/fixtures/hits_interface.tsv`:
```
query	target	prob	fident	alnlen	evalue
PDL1_interface	AF-A0A011PNG3-F1-model_v6	0.65	14.0	20	0.001
PDL1_interface	MGYP000963693850	0.51	9.0	18	0.05
PDL1_interface	AF-D0D044-F1-model_v6	0.40	8.0	15	0.2
PDL1_interface	AF-E0E055-F1-model_v6	0.72	12.0	22	0.001
```

- [ ] **Step 2: Write failing tests**

Create `tests/test_run_foldseek_3strategy.py`:

```python
from pathlib import Path
import pytest
import pandas as pd
from scripts.stage2.run_foldseek_3strategy import parse_hits_tsv, compute_intersection

FIX = Path(__file__).parent / "fixtures"


def test_parse_hits_tsv_returns_set_above_threshold():
    hits = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5)
    assert "AF-A0A011PNG3-F1-model_v6" in hits
    assert "AF-C0C033-F1-model_v6" not in hits   # prob=0.30 < 0.5


def test_parse_hits_tsv_also_returns_prob_map():
    _, prob_map = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5, return_prob=True)
    assert abs(prob_map["AF-A0A011PNG3-F1-model_v6"] - 0.82) < 1e-6


def test_compute_intersection_3of3():
    full = {"A", "B", "C"}
    igv  = {"A", "B", "D"}
    iface = {"A", "C", "D"}
    result = compute_intersection(full, igv, iface, mode="3of3")
    assert result == {"A"}


def test_compute_intersection_respects_mode():
    full = {"A", "B"}
    igv  = {"A", "C"}
    iface = {"D"}
    result = compute_intersection(full, igv, iface, mode="3of3")
    assert result == set()


def test_intersection_from_fixture_files():
    full, _ = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5, return_prob=True)
    igv, _  = parse_hits_tsv(FIX / "hits_IgV.tsv", prob_min=0.5, return_prob=True)
    iface, _ = parse_hits_tsv(FIX / "hits_interface.tsv", prob_min=0.5, return_prob=True)
    result = compute_intersection(full, igv, iface, mode="3of3")
    # AF-A0A011PNG3: full=0.82 ✓, IgV=0.78 ✓, interface=0.65 ✓ -> PASS
    assert "AF-A0A011PNG3-F1-model_v6" in result
    # MGYP000963693850: full=0.55 ✓, IgV=0.48 ✗ -> FAIL (3of3)
    assert "MGYP000963693850" not in result
```

- [ ] **Step 3: Run to verify failure**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_run_foldseek_3strategy.py -v
```

Expected: FAIL with `ModuleNotFoundError`

- [ ] **Step 4: Implement run_foldseek_3strategy.py**

Create `scripts/stage2/run_foldseek_3strategy.py`:

```python
"""Run 3-strategy Foldseek searches and compute 3-of-3 intersection."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

FOLDSEEK_COLUMNS = "query,target,prob,fident,alnlen,evalue"


def run_foldseek_search(
    query_pdb: Path,
    db_prefix: Path,
    out_tsv: Path,
    threads: int = 16,
    sensitivity: float = 9.5,
) -> None:
    """Run `foldseek easy-search` query vs candidates_db."""
    check_wsl_tools(["foldseek"])
    tmp_dir = out_tsv.parent / "tmp_foldseek"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "foldseek", "easy-search",
        to_wsl_path(query_pdb),
        to_wsl_path(db_prefix),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--format-output", FOLDSEEK_COLUMNS,
        "--alignment-type", "2",   # 3Di+AA (default, fast)
        "-e", "1000",              # permissive e-value: get all hits
        "-s", str(sensitivity),
        "--max-seqs", "10000",     # return all candidates
        "--threads", str(threads),
    ])


def parse_hits_tsv(
    hits_tsv: Path,
    prob_min: float = 0.5,
    return_prob: bool = False,
) -> set[str] | tuple[set[str], dict[str, float]]:
    """Parse Foldseek output TSV. Return set of target IDs passing prob_min.

    If return_prob=True, also return {target_id: best_prob} mapping.
    """
    df = pd.read_csv(hits_tsv, sep="\t",
                     names=["query", "target", "prob", "fident", "alnlen", "evalue"])
    passing = df[df["prob"] >= prob_min]
    ids = set(passing["target"].tolist())
    if not return_prob:
        return ids
    prob_map = dict(zip(passing["target"], passing["prob"]))
    return ids, prob_map


def compute_intersection(
    full: set[str],
    igv: set[str],
    interface: set[str],
    mode: str = "3of3",
) -> set[str]:
    """Return candidates passing the intersection criterion.

    mode='3of3': must be in all three sets.
    """
    if mode == "3of3":
        return full & igv & interface
    raise ValueError(f"Unknown intersection mode: {mode!r}")


def run_3strategy(
    refs_dir: Path,
    db_prefix: Path,
    hits_dir: Path,
    prob_min: float,
    mode: str,
    threads: int,
) -> tuple[set[str], dict[str, dict[str, float]]]:
    """Run all 3 queries and return (intersection_set, {target: {strategy: prob}})."""
    queries = {
        "full": refs_dir / "PDL1_full.pdb",
        "IgV": refs_dir / "PDL1_IgV.pdb",
        "interface": refs_dir / "PDL1_interface.pdb",
    }
    hits_dir.mkdir(parents=True, exist_ok=True)
    prob_maps: dict[str, dict[str, float]] = {}
    hit_sets: dict[str, set[str]] = {}

    for strategy, query_pdb in queries.items():
        out_tsv = hits_dir / f"hits_{strategy}.tsv"
        print(f"  [{strategy}] running Foldseek search...")
        run_foldseek_search(query_pdb, db_prefix, out_tsv, threads=threads)
        ids, prob_map = parse_hits_tsv(out_tsv, prob_min=prob_min, return_prob=True)
        hit_sets[strategy] = ids
        for tid, prob in prob_map.items():
            prob_maps.setdefault(tid, {})[strategy] = prob
        print(f"  [{strategy}] {len(ids)} hits with prob >= {prob_min}")

    intersection = compute_intersection(
        hit_sets["full"], hit_sets["IgV"], hit_sets["interface"], mode=mode
    )
    print(f"  3-of-3 intersection: {len(intersection)} candidates")

    # Save intersection TSV
    rows = []
    for tid in intersection:
        row = {"target_id": tid}
        row.update({f"fs_prob_{s}": prob_maps.get(tid, {}).get(s, float("nan"))
                    for s in ["full", "IgV", "interface"]})
        rows.append(row)
    out_df = pd.DataFrame(rows)
    out_path = hits_dir / "intersection.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"  Intersection saved: {out_path}")
    return intersection, prob_maps


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    run_3strategy(
        refs_dir=Path(cfg["paths"]["refs_dir"]),
        db_prefix=Path(s2["foldseek_db_dir"]) / "candidates_db",
        hits_dir=Path(s2["foldseek_hits_dir"]),
        prob_min=s2["foldseek_prob_min"],
        mode=s2["intersection_mode"],
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
```

- [ ] **Step 5: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_run_foldseek_3strategy.py -v
```

Expected: 5 PASSED

- [ ] **Step 6: Commit**

```bash
git add scripts/stage2/run_foldseek_3strategy.py tests/test_run_foldseek_3strategy.py tests/fixtures/hits_full.tsv tests/fixtures/hits_IgV.tsv tests/fixtures/hits_interface.tsv
git commit -m "feat(stage2): foldseek 3-strategy search + 3-of-3 intersection"
```

---

## Task 6: run_tmalign.py

**Files:**
- Create: `scripts/stage2/run_tmalign.py`
- Create: `tests/test_run_tmalign.py`

- [ ] **Step 1: Write failing tests**

Create `tests/test_run_tmalign.py`:

```python
import pytest
from scripts.stage2.run_tmalign import parse_tmalign_output, select_tm_score


SAMPLE_OUTPUT = """
Name of Structure_1: candidate.pdb:A Length= 120
Name of Structure_2: PDL1_full.pdb:A Length= 220

Aligned length= 89, RMSD=   3.45, Seq_ID=n_identical/n_aligned= 0.090

TM-score= 0.54321 (if normalized by length of Structure_1, i.e., candidate.pdb:A)
TM-score= 0.23456 (if normalized by length of Structure_2, i.e., PDL1_full.pdb:A)
"""


def test_parse_tmalign_output_extracts_both_scores():
    s1, s2 = parse_tmalign_output(SAMPLE_OUTPUT)
    assert abs(s1 - 0.54321) < 1e-5
    assert abs(s2 - 0.23456) < 1e-5


def test_parse_tmalign_output_raises_on_missing():
    with pytest.raises(ValueError, match="TM-score"):
        parse_tmalign_output("no scores here")


def test_select_tm_score_takes_max():
    score = select_tm_score(0.54, 0.23)
    assert score == 0.54


def test_select_tm_score_handles_reversed():
    score = select_tm_score(0.20, 0.65)
    assert score == 0.65
```

- [ ] **Step 2: Run to verify failure**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_run_tmalign.py -v
```

Expected: FAIL with `ModuleNotFoundError`

- [ ] **Step 3: Implement run_tmalign.py**

Create `scripts/stage2/run_tmalign.py`:

```python
"""Run TM-align for precise structural similarity scoring of intersection candidates."""
from __future__ import annotations
import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

TM_SCORE_RX = re.compile(r"TM-score=\s+(\d+\.\d+)")


def parse_tmalign_output(stdout: str) -> tuple[float, float]:
    """Parse TM-align stdout. Returns (score_normalized_by_s1, score_normalized_by_s2)."""
    matches = TM_SCORE_RX.findall(stdout)
    if len(matches) < 2:
        raise ValueError(f"Expected 2 TM-score lines in TM-align output, got {len(matches)}")
    return float(matches[0]), float(matches[1])


def select_tm_score(score_s1: float, score_s2: float) -> float:
    """Return max of both TM-score normalizations as the representative score."""
    return max(score_s1, score_s2)


def run_tmalign_pair(candidate_pdb: Path, reference_pdb: Path) -> tuple[float, float]:
    """Run TMalign and return (tm_score_by_candidate, tm_score_by_reference)."""
    check_wsl_tools(["TMalign"])
    result = wsl_run(
        ["TMalign", to_wsl_path(candidate_pdb), to_wsl_path(reference_pdb)],
        capture_output=True,
    )
    stdout = result.stdout.decode("utf-8", errors="replace")
    return parse_tmalign_output(stdout)


def run_tmalign_batch(
    intersection_tsv: Path,
    structures_dir: Path,
    refs_dir: Path,
    out_tsv: Path,
    tmalign_min: float,
) -> pd.DataFrame:
    """Score all intersection candidates with TM-align vs full and IgV references."""
    df = pd.read_csv(intersection_tsv, sep="\t")
    full_ref = refs_dir / "PDL1_full.pdb"
    igv_ref = refs_dir / "PDL1_IgV.pdb"

    rows = []
    for _, row in df.iterrows():
        tid = row["target_id"]
        # Locate structure file: try afdb/ then mgnify/
        pdb_path = _find_structure(tid, structures_dir)
        if pdb_path is None:
            print(f"  [SKIP] structure not found for {tid}")
            continue

        try:
            s1_full, s2_full = run_tmalign_pair(pdb_path, full_ref)
            s1_igv, s2_igv = run_tmalign_pair(pdb_path, igv_ref)
        except Exception as e:
            print(f"  [ERROR] TM-align failed for {tid}: {e}")
            continue

        tm_full = select_tm_score(s1_full, s2_full)
        tm_igv = select_tm_score(s1_igv, s2_igv)
        if tm_full < tmalign_min:
            print(f"  [FAIL] {tid}: TM-score(full)={tm_full:.3f} < {tmalign_min}")
            continue

        rows.append({
            "target_id": tid,
            "tm_score_full": round(tm_full, 4),
            "tm_score_igv": round(tm_igv, 4),
            **{k: row[k] for k in row.index if k.startswith("fs_prob_")},
        })
        print(f"  [PASS] {tid}: TM-score(full)={tm_full:.3f}, TM-score(IgV)={tm_igv:.3f}")

    out_df = pd.DataFrame(rows)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)
    print(f"TM-align survivors: {len(out_df)} -> {out_tsv}")
    return out_df


def _find_structure(target_id: str, structures_dir: Path) -> Path | None:
    """Return PDB path for a target_id, searching afdb/ then mgnify/."""
    for subdir in ["afdb", "mgnify"]:
        candidates = list((structures_dir / subdir).glob(f"{target_id.split('.')[0]}*.pdb"))
        if candidates:
            return candidates[0]
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    run_tmalign_batch(
        intersection_tsv=Path(s2["foldseek_hits_dir"]) / "intersection.tsv",
        structures_dir=Path(s2["structures_dir"]),
        refs_dir=Path(cfg["paths"]["refs_dir"]),
        out_tsv=Path(s2["tmalign_dir"]) / "tmalign_scores.tsv",
        tmalign_min=s2["tmalign_min"],
    )


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_run_tmalign.py -v
```

Expected: 4 PASSED

- [ ] **Step 5: Commit**

```bash
git add scripts/stage2/run_tmalign.py tests/test_run_tmalign.py
git commit -m "feat(stage2): run_tmalign - TM-align batch scoring of intersection candidates"
```

---

## Task 7: filter_human_homology.py

**Files:**
- Create: `scripts/stage2/filter_human_homology.py`
- Create: `tests/test_filter_human_homology.py`
- Create: `tests/fixtures/sample_candidates.fasta`

- [ ] **Step 1: Create fixture FASTA**

Create `tests/fixtures/sample_candidates.fasta`:
```
>AF-A0A011PNG3-F1-model_v6
MKTIIALSYIFCLVFADYKDDDDK
>MGYP000963693850
MAKLLVFGASTVALAASAPAQAATAP
```

- [ ] **Step 2: Write failing tests**

Create `tests/test_filter_human_homology.py`:

```python
from pathlib import Path
import pytest
from scripts.stage2.filter_human_homology import (
    label_homology,
    extract_seqres_from_pdb,
    parse_mmseqs_hits,
)

FIX = Path(__file__).parent / "fixtures"

SAMPLE_PDB_LINES = """\
SEQRES   1 A   10  MET LYS THR ILE ILE ALA LEU SER TYR ILE
SEQRES   2 A   10  PHE CYS LEU VAL PHE ALA
ATOM      1  N   MET A   1      11.000  10.000   9.000  1.00 50.00           N
"""


def test_extract_seqres_from_pdb_returns_sequence():
    seq = extract_seqres_from_pdb(SAMPLE_PDB_LINES.splitlines())
    assert "MKT" in seq or len(seq) > 5  # some residues extracted


def test_label_homology_hard_exclude():
    label = label_homology(evalue=1e-15, identity=45.0,
                           evalue_max=1e-10, identity_min=30.0)
    assert label == "hard_excluded"


def test_label_homology_soft_hgt():
    label = label_homology(evalue=1e-15, identity=20.0,
                           evalue_max=1e-10, identity_min=30.0)
    assert label == "soft_hgt"


def test_label_homology_none():
    label = label_homology(evalue=0.5, identity=5.0,
                           evalue_max=1e-10, identity_min=30.0)
    assert label == "none"


def test_parse_mmseqs_hits_returns_dict(tmp_path):
    hits_file = tmp_path / "hits.tsv"
    hits_file.write_text(
        "AF-A0A011PNG3-F1-model_v6\tHSPA1A\t45.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200\n"
        "MGYP000963693850\tTP53\t12.0\t80\t0\t0\t1\t80\t1\t80\t0.1\t50\n"
    )
    result = parse_mmseqs_hits(hits_file)
    assert result["AF-A0A011PNG3-F1-model_v6"]["evalue"] == pytest.approx(1e-20)
    assert result["AF-A0A011PNG3-F1-model_v6"]["identity"] == pytest.approx(45.0)
    assert "MGYP000963693850" not in result  # evalue=0.1 not significant
```

- [ ] **Step 3: Run to verify failure**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_filter_human_homology.py -v
```

Expected: FAIL with `ModuleNotFoundError`

- [ ] **Step 4: Implement filter_human_homology.py**

Create `scripts/stage2/filter_human_homology.py`:

```python
"""MMseqs2 human homology filter: hard-exclude + soft-tag HGT candidates."""
from __future__ import annotations
import argparse
import sys
import textwrap
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def extract_seqres_from_pdb(lines: list[str]) -> str:
    """Extract protein sequence from SEQRES records in a PDB file."""
    residues = []
    for line in lines:
        if line.startswith("SEQRES"):
            parts = line.split()
            residues.extend(parts[4:])
    return "".join(THREE_TO_ONE.get(r, "X") for r in residues)


def label_homology(
    evalue: float,
    identity: float,
    evalue_max: float,
    identity_min: float,
) -> str:
    """Return 'hard_excluded', 'soft_hgt', or 'none'."""
    if evalue < evalue_max and identity >= identity_min:
        return "hard_excluded"
    if evalue < evalue_max and identity >= 10.0:
        return "soft_hgt"
    return "none"


def parse_mmseqs_hits(hits_tsv: Path, evalue_threshold: float = 1e-3) -> dict[str, dict]:
    """Parse MMseqs2 easy-search output. Return {query: {evalue, identity}} for significant hits."""
    cols = ["query", "target", "fident", "alnlen", "mismatch", "gapopen",
            "qstart", "qend", "tstart", "tend", "evalue", "bits"]
    df = pd.read_csv(hits_tsv, sep="\t", names=cols)
    # Keep only best hit per query (lowest evalue)
    sig = df[df["evalue"] < evalue_threshold].sort_values("evalue")
    result = {}
    for query, grp in sig.groupby("query"):
        best = grp.iloc[0]
        result[query] = {"evalue": float(best["evalue"]), "identity": float(best["fident"])}
    return result


def build_candidate_fasta(target_ids: list[str], structures_dir: Path, out_fasta: Path) -> None:
    """Extract sequences from PDB SEQRES and write FASTA."""
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fasta, "w") as f:
        for tid in target_ids:
            pdb_path = _find_structure(tid, structures_dir)
            if pdb_path is None:
                continue
            seq = extract_seqres_from_pdb(pdb_path.read_text(errors="replace").splitlines())
            if not seq:
                continue
            f.write(f">{tid}\n")
            for chunk in textwrap.wrap(seq, 60):
                f.write(chunk + "\n")


def _find_structure(target_id: str, structures_dir: Path) -> Path | None:
    base = target_id.split(".")[0]
    for subdir in ["afdb", "mgnify"]:
        candidates = list((structures_dir / subdir).glob(f"{base}*.pdb"))
        if candidates:
            return candidates[0]
    return None


def run_mmseqs_human_filter(
    candidates_fasta: Path,
    human_fasta: Path,
    out_tsv: Path,
    threads: int = 16,
) -> None:
    """Run MMseqs2 easy-search: candidate proteins vs human proteome."""
    check_wsl_tools(["mmseqs"])
    if not human_fasta.exists():
        raise FileNotFoundError(
            f"Human proteome FASTA not found: {human_fasta}\n"
            "Download with:\n"
            "  .venv\\Scripts\\python.exe -m scripts.stage2.filter_human_homology --download-human"
        )
    tmp_dir = out_tsv.parent / "tmp_mmseqs_human"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "mmseqs", "easy-search",
        to_wsl_path(candidates_fasta),
        to_wsl_path(human_fasta),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--threads", str(threads),
        "-e", "1e-3",
        "--format-output", "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits",
    ])


def apply_homology_labels(
    tmalign_tsv: Path,
    hits_tsv: Path,
    evalue_max: float,
    identity_min: float,
) -> pd.DataFrame:
    """Join TM-align survivors with homology hits and add human_homology column."""
    df = pd.read_csv(tmalign_tsv, sep="\t")
    hit_map = parse_mmseqs_hits(hits_tsv) if hits_tsv.exists() else {}
    labels = []
    for tid in df["target_id"]:
        if tid in hit_map:
            h = hit_map[tid]
            labels.append(label_homology(h["evalue"], h["identity"], evalue_max, identity_min))
        else:
            labels.append("none")
    df["human_homology"] = labels
    # Hard-exclude from the output pool
    before = len(df)
    df = df[df["human_homology"] != "hard_excluded"].copy()
    print(f"Human homology filter: {before - len(df)} hard-excluded, {len(df)} remain")
    return df


def download_human_proteome(out_fasta: Path) -> None:
    """Download UniProt Human Reviewed proteome as FASTA."""
    import requests
    url = (
        "https://rest.uniprot.org/uniprotkb/stream"
        "?format=fasta&query=reviewed:true+AND+organism_id:9606"
    )
    print(f"Downloading human proteome → {out_fasta} ...")
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(out_fasta, "wb") as f:
            for chunk in r.iter_content(chunk_size=8192):
                f.write(chunk)
    print("Done.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--download-human", action="store_true",
                   help="Download human proteome FASTA then exit")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    human_fasta = Path(s2["human_proteome_fasta"])

    if args.download_human:
        download_human_proteome(human_fasta)
        return

    # Build candidate FASTA from PDB SEQRES
    tmalign_tsv = Path(s2["tmalign_dir"]) / "tmalign_scores.tsv"
    survivors = pd.read_csv(tmalign_tsv, sep="\t")["target_id"].tolist()
    candidates_fasta = Path(s2["homology_dir"]) / "candidates_all.fasta"
    build_candidate_fasta(survivors, Path(s2["structures_dir"]), candidates_fasta)

    # Run MMseqs2
    human_hits_tsv = Path(s2["homology_dir"]) / "human_hits.tsv"
    run_mmseqs_human_filter(candidates_fasta, human_fasta, human_hits_tsv, threads=args.threads)

    # Apply labels (modifies tmalign_tsv in-place, saves to homology_dir)
    hcfg = cfg["human_homology_exclude"]
    filtered = apply_homology_labels(
        tmalign_tsv, human_hits_tsv,
        evalue_max=hcfg["evalue_max"],
        identity_min=hcfg["identity_min_pct"],
    )
    out = Path(s2["homology_dir"]) / "homology_filtered.tsv"
    filtered.to_csv(out, sep="\t", index=False)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 5: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_filter_human_homology.py -v
```

Expected: 5 PASSED

- [ ] **Step 6: Commit**

```bash
git add scripts/stage2/filter_human_homology.py tests/test_filter_human_homology.py tests/fixtures/sample_candidates.fasta
git commit -m "feat(stage2): filter_human_homology - MMseqs2 human filter with hard/soft labels"
```

---

## Task 8: filter_uhgg.py

**Files:**
- Create: `scripts/stage2/filter_uhgg.py`

- [ ] **Step 1: Implement filter_uhgg.py**

Create `scripts/stage2/filter_uhgg.py`:

```python
"""UHGG gut-source confirmation for MGnify candidates via MMseqs2."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools, to_wsl_path, wsl_run

UHGG_FTP = (
    "wget -c 'http://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes"
    "/human-gut/v2.0/uhgg_catalogue/all_proteins.faa.gz' "
    "-O data/dbs/uhgg_proteins.fasta.gz && "
    "gunzip data/dbs/uhgg_proteins.fasta.gz"
)


def run_mmseqs_uhgg(
    candidates_fasta: Path,
    uhgg_fasta: Path,
    out_tsv: Path,
    identity_min: float,
    coverage_min: float,
    threads: int = 16,
) -> None:
    """Run MMseqs2 easy-search: MGnify candidates vs UHGG protein catalog."""
    check_wsl_tools(["mmseqs"])
    if not uhgg_fasta.exists():
        raise FileNotFoundError(
            f"UHGG protein FASTA not found: {uhgg_fasta}\n"
            f"Download with (in WSL or bash):\n  {UHGG_FTP}"
        )
    tmp_dir = out_tsv.parent / "tmp_mmseqs_uhgg"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    wsl_run([
        "mmseqs", "easy-search",
        to_wsl_path(candidates_fasta),
        to_wsl_path(uhgg_fasta),
        to_wsl_path(out_tsv),
        to_wsl_path(tmp_dir),
        "--threads", str(threads),
        "--min-seq-id", str(identity_min / 100),
        "-c", str(coverage_min / 100),
        "--cov-mode", "0",         # query coverage
        "--format-output", "query,target,fident,alnlen,qcov,evalue,bits",
    ])


def apply_gut_confirmed(
    input_tsv: Path,
    uhgg_hits_tsv: Path,
) -> pd.DataFrame:
    """Add gut_confirmed column to filtered candidates.

    AFDB entries get gut_confirmed=NA.
    MGnify entries: True if in uhgg_hits_tsv, False otherwise.
    """
    df = pd.read_csv(input_tsv, sep="\t")
    confirmed_ids: set[str] = set()
    if uhgg_hits_tsv.exists() and uhgg_hits_tsv.stat().st_size > 0:
        uhgg_df = pd.read_csv(
            uhgg_hits_tsv, sep="\t",
            names=["query", "target", "fident", "alnlen", "qcov", "evalue", "bits"],
        )
        confirmed_ids = set(uhgg_df["query"].tolist())

    def _gut_confirmed(row):
        if row["source_db"] == "AFDB":
            return "NA"
        return "True" if row["target_id"] in confirmed_ids else "False"

    df["gut_confirmed"] = df.apply(_gut_confirmed, axis=1)
    unresolved = (df["gut_confirmed"] == "False").sum()
    print(f"UHGG gut confirmation: {len(confirmed_ids)} confirmed, {unresolved} mgn_unresolved (kept)")
    return df


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]

    # Build FASTA for MGnify survivors only
    homology_tsv = Path(s2["homology_dir"]) / "homology_filtered.tsv"
    df = pd.read_csv(homology_tsv, sep="\t")
    mgnify_ids = df[df["source_db"] == "MGnify"]["target_id"].tolist()

    from scripts.stage2.filter_human_homology import build_candidate_fasta
    mgnify_fasta = Path(s2["uhgg_dir"]) / "mgnify_candidates.fasta"
    build_candidate_fasta(mgnify_ids, Path(s2["structures_dir"]), mgnify_fasta)

    uhgg_hits_tsv = Path(s2["uhgg_dir"]) / "uhgg_hits.tsv"
    run_mmseqs_uhgg(
        candidates_fasta=mgnify_fasta,
        uhgg_fasta=Path(s2["uhgg_proteins_fasta"]),
        out_tsv=uhgg_hits_tsv,
        identity_min=s2["uhgg_identity_min"],
        coverage_min=s2["uhgg_coverage_min"],
        threads=args.threads,
    )

    result = apply_gut_confirmed(homology_tsv, uhgg_hits_tsv)
    out = Path(s2["uhgg_dir"]) / "uhgg_annotated.tsv"
    result.to_csv(out, sep="\t", index=False)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Verify import**

```powershell
.venv\Scripts\python.exe -c "from scripts.stage2.filter_uhgg import apply_gut_confirmed; print('ok')"
```

Expected: `ok`

- [ ] **Step 3: Commit**

```bash
git add scripts/stage2/filter_uhgg.py
git commit -m "feat(stage2): filter_uhgg - MMseqs2 UHGG gut-source confirmation for MGnify hits"
```

---

## Task 9: merge_stage2_pool.py

**Files:**
- Create: `scripts/stage2/merge_stage2_pool.py`
- Create: `tests/test_merge_stage2_pool.py`

- [ ] **Step 1: Write failing tests**

Create `tests/test_merge_stage2_pool.py`:

```python
import pytest
import pandas as pd
from pathlib import Path
from scripts.stage2.merge_stage2_pool import merge_stage2_pool

FIX = Path(__file__).parent / "fixtures"


def _make_uhgg_tsv(tmp_path):
    f = tmp_path / "uhgg_annotated.tsv"
    f.write_text(
        "target_id\tsource_db\ttm_score_full\ttm_score_igv\tfs_prob_full\tfs_prob_igv\t"
        "fs_prob_interface\thuman_homology\tgut_confirmed\n"
        "AF-A0A011PNG3-F1-model_v6\tAFDB\t0.62\t0.55\t0.82\t0.78\t0.65\tnone\tNA\n"
        "MGYP000963693850\tMGnify\t0.51\t0.48\t0.55\t0.48\t0.51\tsoft_hgt\tTrue\n"
    )
    return f


def _make_stage1_pool(tmp_path):
    f = tmp_path / "candidate_pool.tsv"
    f.write_text(
        "target_id\torganism\tphylum\tseq_identity\taln_length\tnotes\n"
        "AF-A0A011PNG3-F1-model_v6\tBacteroidota bacterium\tFCB group\t12.5\t110\tfull/cluster@rank1\n"
        "MGYP000963693850\t\t\t8.0\t88\tsearch@rank5\n"
    )
    return f


def test_merge_produces_correct_schema(tmp_path):
    uhgg = _make_uhgg_tsv(tmp_path)
    pool1 = _make_stage1_pool(tmp_path)
    out = tmp_path / "stage2_pool.tsv"
    df = merge_stage2_pool(uhgg_tsv=uhgg, stage1_pool=pool1, out_tsv=out)
    expected_cols = [
        "target_id", "source_db", "tm_score_full", "tm_score_igv",
        "fs_prob_full", "fs_prob_igv", "fs_prob_interface",
        "seq_identity", "aln_length", "organism", "phylum",
        "gut_confirmed", "human_homology", "notes",
    ]
    assert list(df.columns) == expected_cols
    assert out.exists()


def test_merge_inherits_stage1_organism(tmp_path):
    uhgg = _make_uhgg_tsv(tmp_path)
    pool1 = _make_stage1_pool(tmp_path)
    out = tmp_path / "stage2_pool.tsv"
    df = merge_stage2_pool(uhgg_tsv=uhgg, stage1_pool=pool1, out_tsv=out)
    afdb_row = df[df["target_id"] == "AF-A0A011PNG3-F1-model_v6"].iloc[0]
    assert afdb_row["organism"] == "Bacteroidota bacterium"
    assert afdb_row["phylum"] == "FCB group"
```

- [ ] **Step 2: Run to verify failure**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_merge_stage2_pool.py -v
```

Expected: FAIL with `ModuleNotFoundError`

- [ ] **Step 3: Implement merge_stage2_pool.py**

Create `scripts/stage2/merge_stage2_pool.py`:

```python
"""Merge all Stage 2 filter results into final stage2_pool.tsv."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

SCHEMA = [
    "target_id", "source_db", "tm_score_full", "tm_score_igv",
    "fs_prob_full", "fs_prob_igv", "fs_prob_interface",
    "seq_identity", "aln_length", "organism", "phylum",
    "gut_confirmed", "human_homology", "notes",
]


def merge_stage2_pool(
    uhgg_tsv: Path,
    stage1_pool: Path,
    out_tsv: Path,
) -> pd.DataFrame:
    """Join UHGG-annotated Stage 2 survivors with Stage 1 metadata."""
    df = pd.read_csv(uhgg_tsv, sep="\t")
    s1 = pd.read_csv(stage1_pool, sep="\t")[
        ["target_id", "organism", "phylum", "seq_identity", "aln_length", "notes"]
    ].rename(columns={"seq_identity": "_s1_seqid", "aln_length": "_s1_alnlen"})

    merged = df.merge(s1, on="target_id", how="left")

    # Use Stage 1 seq_identity/aln_length only where Stage 2 doesn't have them
    if "seq_identity" not in merged.columns:
        merged["seq_identity"] = merged["_s1_seqid"]
        merged["aln_length"] = merged["_s1_alnlen"]

    # Use Stage 1 notes as the base provenance
    if "notes" not in merged.columns:
        merged["notes"] = merged.get("_s1_notes", "")

    out = merged[SCHEMA].copy()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)
    _print_summary(out)
    return out


def _print_summary(df: pd.DataFrame) -> None:
    print(f"\n=== Stage 2 pool summary ===")
    print(f"Total candidates: {len(df)}")
    by_source = df.groupby("source_db").size()
    for src, cnt in by_source.items():
        print(f"  {src}: {cnt}")
    phyla = sorted(df["phylum"].dropna().unique())
    print(f"Phyla ({len(phyla)}): {phyla[:10]}{'...' if len(phyla) > 10 else ''}")
    gut = (df["gut_confirmed"] == "True").sum()
    print(f"MGnify gut-confirmed: {gut}")
    hgt = (df["human_homology"] == "soft_hgt").sum()
    print(f"HGT candidates (soft_hgt): {hgt}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    merge_stage2_pool(
        uhgg_tsv=Path(s2["uhgg_dir"]) / "uhgg_annotated.tsv",
        stage1_pool=Path("results/stage1_online/candidate_pool.tsv"),
        out_tsv=Path(s2["stage2_pool"]),
    )


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run tests to verify pass**

```powershell
.venv\Scripts\python.exe -m pytest tests/test_merge_stage2_pool.py -v
```

Expected: 2 PASSED

- [ ] **Step 5: Commit**

```bash
git add scripts/stage2/merge_stage2_pool.py tests/test_merge_stage2_pool.py
git commit -m "feat(stage2): merge_stage2_pool - final pool with Stage 1 provenance + schema"
```

---

## Task 10: run_stage2_pipeline.py (Orchestrator)

**Files:**
- Create: `scripts/stage2/run_stage2_pipeline.py`

- [ ] **Step 1: Implement run_stage2_pipeline.py**

Create `scripts/stage2/run_stage2_pipeline.py`:

```python
"""Stage 2 pipeline orchestrator: runs all 8 steps in sequence."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.stage2.download_structures import main as download_main
from scripts.stage2.build_foldseek_db import build_db
from scripts.stage2.run_foldseek_3strategy import run_3strategy
from scripts.stage2.run_tmalign import run_tmalign_batch
from scripts.stage2.filter_human_homology import (
    build_candidate_fasta, run_mmseqs_human_filter, apply_homology_labels,
    download_human_proteome,
)
from scripts.stage2.filter_uhgg import run_mmseqs_uhgg, apply_gut_confirmed
from scripts.stage2.merge_stage2_pool import merge_stage2_pool


def run_pipeline(config_path: Path = Path("config.yaml"), threads: int = 16) -> None:
    cfg = yaml.safe_load(config_path.read_text())
    s2 = cfg["stage2"]
    hcfg = cfg["human_homology_exclude"]
    refs_dir = Path(cfg["paths"]["refs_dir"])

    structures_dir = Path(s2["structures_dir"])
    db_dir = Path(s2["foldseek_db_dir"])
    hits_dir = Path(s2["foldseek_hits_dir"])
    tmalign_dir = Path(s2["tmalign_dir"])
    homology_dir = Path(s2["homology_dir"])
    uhgg_dir = Path(s2["uhgg_dir"])
    stage1_pool = Path("results/stage1_online/candidate_pool.tsv")
    human_fasta = Path(s2["human_proteome_fasta"])
    uhgg_fasta = Path(s2["uhgg_proteins_fasta"])

    # Step 1: Download structures
    print("\n[Step 1] Downloading candidate structures...")
    download_main(stage1_pool, structures_dir, Path(s2["download_failures"]))

    # Step 2: Build Foldseek DB
    print("\n[Step 2] Building Foldseek database...")
    db_prefix = build_db(structures_dir, db_dir, threads=threads)

    # Step 3+4: 3-strategy search + intersection
    print("\n[Step 3+4] Running 3-strategy Foldseek search + intersection...")
    intersection, prob_maps = run_3strategy(
        refs_dir=refs_dir,
        db_prefix=db_prefix,
        hits_dir=hits_dir,
        prob_min=s2["foldseek_prob_min"],
        mode=s2["intersection_mode"],
        threads=threads,
    )
    if len(intersection) < 30:
        print(f"\n⚠ WARNING: Only {len(intersection)} candidates passed 3-of-3 intersection.")
        print("  Consider relaxing to 2-of-3 mode in config.yaml (intersection_mode: '2of3').")

    # Step 5: TM-align scoring
    print("\n[Step 5] Running TM-align precise scoring...")
    tmalign_tsv = tmalign_dir / "tmalign_scores.tsv"
    run_tmalign_batch(
        intersection_tsv=hits_dir / "intersection.tsv",
        structures_dir=structures_dir,
        refs_dir=refs_dir,
        out_tsv=tmalign_tsv,
        tmalign_min=s2["tmalign_min"],
    )

    # Step 6: Human homology filter
    print("\n[Step 6] Running MMseqs2 human homology filter...")
    if not human_fasta.exists():
        print("  Downloading human proteome...")
        download_human_proteome(human_fasta)
    from pandas import read_csv
    survivors = read_csv(tmalign_tsv, sep="\t")["target_id"].tolist()
    candidates_fasta = homology_dir / "candidates_all.fasta"
    build_candidate_fasta(survivors, structures_dir, candidates_fasta)
    human_hits_tsv = homology_dir / "human_hits.tsv"
    run_mmseqs_human_filter(candidates_fasta, human_fasta, human_hits_tsv, threads=threads)
    filtered_df = apply_homology_labels(
        tmalign_tsv, human_hits_tsv,
        evalue_max=hcfg["evalue_max"],
        identity_min=hcfg["identity_min_pct"],
    )
    homology_filtered = homology_dir / "homology_filtered.tsv"
    filtered_df.to_csv(homology_filtered, sep="\t", index=False)

    # Step 7: UHGG gut confirmation
    print("\n[Step 7] Running UHGG gut-source confirmation...")
    mgnify_ids = filtered_df[filtered_df["source_db"] == "MGnify"]["target_id"].tolist()
    mgnify_fasta = uhgg_dir / "mgnify_candidates.fasta"
    build_candidate_fasta(mgnify_ids, structures_dir, mgnify_fasta)
    uhgg_hits_tsv = uhgg_dir / "uhgg_hits.tsv"
    if not uhgg_fasta.exists():
        print(f"\n⚠ UHGG FASTA not found: {uhgg_fasta}")
        print(f"  Download instructions printed. Skipping UHGG step.")
        print(f"  Run: wsl bash -c \"{s2.get('uhgg_download_cmd', 'see filter_uhgg.py')}\"")
        uhgg_hits_tsv.parent.mkdir(parents=True, exist_ok=True)
        uhgg_hits_tsv.write_text("")   # empty → all MGnify marked unresolved
    else:
        run_mmseqs_uhgg(
            candidates_fasta=mgnify_fasta,
            uhgg_fasta=uhgg_fasta,
            out_tsv=uhgg_hits_tsv,
            identity_min=s2["uhgg_identity_min"],
            coverage_min=s2["uhgg_coverage_min"],
            threads=threads,
        )
    uhgg_annotated = uhgg_dir / "uhgg_annotated.tsv"
    annotated_df = apply_gut_confirmed(homology_filtered, uhgg_hits_tsv)
    annotated_df.to_csv(uhgg_annotated, sep="\t", index=False)

    # Step 8: Final merge
    print("\n[Step 8] Merging final Stage 2 pool...")
    merge_stage2_pool(
        uhgg_tsv=uhgg_annotated,
        stage1_pool=stage1_pool,
        out_tsv=Path(s2["stage2_pool"]),
    )
    print(f"\n✓ Stage 2 complete: {s2['stage2_pool']}")


def main():
    p = argparse.ArgumentParser(description="Run the full Stage 2 pipeline.")
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    run_pipeline(Path(args.config), threads=args.threads)


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Verify import**

```powershell
.venv\Scripts\python.exe -c "from scripts.stage2.run_stage2_pipeline import run_pipeline; print('ok')"
```

Expected: `ok`

- [ ] **Step 3: Run full test suite**

```powershell
.venv\Scripts\python.exe -m pytest tests/ -v --tb=short
```

Expected: All tests pass (including existing 22 + new Stage 2 tests)

- [ ] **Step 4: Commit**

```bash
git add scripts/stage2/run_stage2_pipeline.py
git commit -m "feat(stage2): run_stage2_pipeline - orchestrator for all 8 Stage 2 steps"
```

---

## Task 11: Run Stage 2 Pipeline

> ⚠️ **Requires WSL2 + Foldseek/TM-align/MMseqs2 installed** (see PREREQUISITE at top).
> 
> Also requires UHGG FASTA downloaded (can be skipped — MGnify hits will be marked `mgn_unresolved`).

- [ ] **Step 1: Download human proteome** (one-time setup, ~30 MB)

```powershell
.venv\Scripts\python.exe -m scripts.stage2.filter_human_homology --download-human
```

Expected: `data/dbs/human_proteome.fasta` created.

- [ ] **Step 2: (Optional) Download UHGG proteins** (~5 GB compressed, 20 GB decompressed)

In WSL terminal:
```bash
mkdir -p /mnt/d/Desktop/Claude_code/PD_1_bacteria_screening/data/dbs
wget -c "http://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0/uhgg_catalogue/all_proteins.faa.gz" \
     -O /mnt/d/Desktop/Claude_code/PD_1_bacteria_screening/data/dbs/uhgg_proteins.fasta.gz
gunzip /mnt/d/Desktop/Claude_code/PD_1_bacteria_screening/data/dbs/uhgg_proteins.fasta.gz
```

- [ ] **Step 3: Run full Stage 2 pipeline**

```powershell
.venv\Scripts\python.exe -m scripts.stage2.run_stage2_pipeline --threads 16
```

Expected output (approximate):
```
[Step 1] Downloading candidate structures...
Done. ~3700 structures downloaded, ~200 failed.

[Step 2] Building Foldseek database...
Foldseek DB built: results/stage2/foldseek_db/candidates_db

[Step 3+4] Running 3-strategy Foldseek search + intersection...
  [full] 1800 hits with prob >= 0.5
  [IgV] 1650 hits with prob >= 0.5
  [interface] 900 hits with prob >= 0.5
  3-of-3 intersection: ~150-300 candidates

[Step 5] Running TM-align precise scoring...
  ~100-200 pass TM-score >= 0.5

[Step 6] Running MMseqs2 human homology filter...
  Human homology filter: X hard-excluded, Y remain

[Step 7] Running UHGG gut-source confirmation...
  Z MGnify entries gut-confirmed

[Step 8] Merging final Stage 2 pool...
=== Stage 2 pool summary ===
Total candidates: 50-200
...

✓ Stage 2 complete: results/stage2/stage2_pool.tsv
```

- [ ] **Step 4: Commit results**

```bash
git add results/stage2/stage2_pool.tsv results/stage2/foldseek_hits/intersection.tsv
git add results/stage2/tmalign/tmalign_scores.tsv results/stage2/homology/human_hits.tsv
git commit -m "feat(stage2): stage2_pool.tsv - X candidates after 3-strategy filter + TM-align + homology"
```

---

## Self-Review Notes

- **Spec §4 threshold `tmalign_min=0.5`**: applied in `run_tmalign.py::run_tmalign_batch` ✓
- **Spec §4 `uhgg_identity_min=90, coverage_min=80`**: applied in `filter_uhgg.py::run_mmseqs_uhgg` via `--min-seq-id` and `-c` flags ✓
- **Spec §4 `human_homology hard_excluded`**: applied in `apply_homology_labels`, hard-excluded rows removed before output ✓
- **Spec §5 schema 14 columns**: enforced by `SCHEMA` list in `merge_stage2_pool.py` ✓
- **Spec §6.1 download_failures.tsv**: written in `download_structures.py::main` ✓
- **Spec §6.2 WSL check_wsl_tools**: called at start of every WSL-dependent function ✓
- **Spec §6.3 UHGG missing message**: printed in `filter_uhgg.py` and gracefully handled in pipeline ✓
- **Spec §7 pool < 30 warning**: implemented in orchestrator with explicit message ✓
- **Spec intersection.tsv intermediate file**: saved by `run_3strategy` ✓
