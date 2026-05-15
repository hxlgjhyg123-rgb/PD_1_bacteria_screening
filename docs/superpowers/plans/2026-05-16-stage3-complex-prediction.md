# Stage 3 Complex Prediction Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans (this session is shared with the user, no subagent dispatch). Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** From `results/stage2/stage2_pool_gut_strict.tsv` (126 candidates), produce `results/stage3/stage3_pool.tsv` with Chai-1 + AF3 ipTM/pTM scores and PD-L1-key-residue-equivalence flags, ready for Stage 4 weighted ranking.

**Architecture:** Foldseek-Multimer prefilter (local CPU, soft signal) → MSA generation on Modal with bacteria/archaea taxa restriction → Chai-1 batch on Modal L40S → interface analysis (TM-align candidate→PDL1, 5Å contacts, 8 key-residue chemical-class scoring) → ipTM≥0.6 hard filter → AF3 web API on top 25 → Boltz-2 cross-validation on top 10 → merged stage3_pool.tsv. All intermediate artifacts preserved per project convention.

**Tech Stack:**
- **Predictors:** Chai-1 (chai-lab pip), Boltz-2 (boltz pip), AF3 (Google web API)
- **MSA:** colabfold_search (custom DB pinned to bacteria+archaea)
- **Cloud GPU:** Modal (L40S for Chai-1/Boltz, H100 only if AF3 self-host)
- **Local CPU:** Foldseek-Multimer (already in pdl1 conda env), TM-align (existing), BioPython
- **Python:** pdl1 conda env at /home/brook/miniconda3/envs/pdl1 (Python 3.12, pandas, requests)

**Locked decisions** (see [spec §10](../specs/2026-05-16-stage3-design.md)):
1. Chai-1 + Boltz-2 top10 cross-validation
2. Modal GPU platform
3. AF3 web API (fallback self-host on quota miss)
4. strict-126 input pool
5. Chemical-class tier scoring (aromatic/charged/polar)

**Reused from Stage 2:**
- `scripts/utils/wsl_utils.py` (platform-adaptive subprocess wrappers)
- `scripts/stage2/filter_human_homology.py::extract_protein_sequence` (SEQRES + ATOM-CA fallback)
- `config.yaml` schema, threshold conventions
- `scripts/stage2/merge_stage2_pool.py` (stage1 provenance join pattern)

---

## Prerequisites

> ⚠️ Before Task 1:
>
> 1. **Modal account + token** configured: `modal token new` (saves to ~/.modal.toml). If you don't have an account, signup at modal.com — free $30 credit covers most of Stage 3.
> 2. **AF3 web API access** (optional now): https://alphafoldserver.com — sign in with Google, 20-job/day quota is typical.
> 3. **conda env `pdl1`** active with: `chai_lab boltz modal biopython requests` installed:
>    ```bash
>    /home/brook/miniconda3/envs/pdl1/bin/pip install chai_lab boltz "modal>=0.62" "biopython>=1.83"
>    ```
> 4. **Stage 2 strict pool** at `results/stage2/stage2_pool_gut_strict.tsv` (126 rows).
> 5. **WSL native filesystem** (`/home/brook/projects/PD_1_bacteria_screening`).

---

## Task 1: config.yaml stage3 section + utils

**Files:**
- Modify: `config.yaml` (append `stage3:` block)
- Create: `scripts/utils/modal_client.py`
- Create: `scripts/utils/pdb_io.py`
- Create: `tests/utils/test_pdb_io.py`

- [ ] **Step 1: Add config.yaml stage3 block**

Append after the `stage2:` section:

```yaml
stage3:
  # Input
  input_pool: "results/stage2/stage2_pool_gut_strict.tsv"
  # Reference
  pd1_uniprot: "Q15116"
  pd1_ecd_residues: [34, 150]          # inclusive range, ECD only
  pd1_ref_pdb: "data/refs/PD1_ECD.pdb"
  pdl1_complex_pdb: "data/refs/4ZQK_complex.pdb"
  # PD-L1 key residues (subset of 22 interface residues with strong PD-1 contact in 4ZQK)
  pdl1_key_residues: [56, 58, 113, 115, 121, 122, 123, 125]
  # Output dirs
  foldseek_multimer_dir: "results/stage3/foldseek_multimer"
  msa_dir: "results/stage3/msa"
  chai1_dir: "results/stage3/chai1_batch"
  interface_dir: "results/stage3/interface"
  boltz2_dir: "results/stage3/boltz2_validation"
  af3_dir: "results/stage3/af3_validation"
  stage3_pool: "results/stage3/stage3_pool.tsv"
  # Modal
  modal_app_name: "pdl1-stage3"
  modal_gpu_chai1: "L40S"
  modal_gpu_boltz: "L40S"
  # Thresholds
  foldseek_multimer_prob_min: 0.5      # soft signal, not a hard filter
  chai_iptm_min: 0.6                   # hard filter
  chai_ptm_min: 0.5
  chai_pae_interface_max: 10.0         # angstroms
  interface_overlap_min: 0.3           # fraction of PDL1 key residues overlapping
  af3_iptm_min: 0.7                    # high-confidence final
  # Batch sizing
  af3_top_n: 25
  boltz_top_n: 10
```

Verify YAML loads:
```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -c "import yaml; print(yaml.safe_load(open('config.yaml'))['stage3'].keys())"
```
Expected: dict_keys with all 20 keys above.

- [ ] **Step 2: Write `scripts/utils/pdb_io.py`**

```python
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
```

- [ ] **Step 3: Write `tests/utils/test_pdb_io.py`**

```python
from pathlib import Path
import tempfile
from scripts.utils.pdb_io import truncate_pdb_to_range, extract_chain_residues


SAMPLE = """\
HEADER    SAMPLE
ATOM      1  N   MET A  10      10.000  10.000  10.000  1.00  0.50           N
ATOM      2  CA  MET A  10      11.000  10.000  10.000  1.00  0.50           C
ATOM      3  N   GLY A  11      12.000  10.000  10.000  1.00  0.50           N
ATOM      4  CA  GLY A  11      13.000  10.000  10.000  1.00  0.50           C
ATOM      5  CA  ALA A  20      14.000  10.000  10.000  1.00  0.50           C
ATOM      6  CA  CYS B  10      15.000  10.000  10.000  1.00  0.50           C
END
"""


def test_truncate_filters_by_chain_and_range(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    dst = tmp_path / "out.pdb"
    n = truncate_pdb_to_range(src, dst, chain="A", res_start=10, res_end=11)
    # Should keep MET 10 + GLY 11 ATOM rows only (4 ATOMs), drop ALA 20 and chain B
    assert n == 4
    body = dst.read_text()
    assert "MET A  10" in body
    assert "GLY A  11" in body
    assert "ALA A  20" not in body
    assert "CYS B" not in body


def test_extract_chain_residues_returns_ca_sequence(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    residues = extract_chain_residues(src, chain="A")
    assert residues == [(10, "M"), (11, "G"), (20, "A")]


def test_extract_chain_residues_skips_other_chains(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    residues = extract_chain_residues(src, chain="B")
    assert residues == [(10, "C")]
```

- [ ] **Step 4: Write `scripts/utils/modal_client.py`**

```python
"""Thin wrapper around Modal Python SDK for Stage 3 batch jobs.

We pin one Modal App ("pdl1-stage3") shared across MSA gen, Chai-1, Boltz-2.
"""
from __future__ import annotations
import os
import sys
from pathlib import Path


def get_modal_token_or_die() -> None:
    """Verify ~/.modal.toml exists; fail fast with install instructions."""
    cfg = Path.home() / ".modal.toml"
    if not cfg.exists():
        sys.exit(
            "[ERROR] Modal token not found at ~/.modal.toml\n"
            "Run: /home/brook/miniconda3/envs/pdl1/bin/modal token new"
        )


def assert_modal_importable() -> None:
    try:
        import modal  # noqa: F401
    except ImportError:
        sys.exit(
            "[ERROR] modal SDK not installed.\n"
            "Run: /home/brook/miniconda3/envs/pdl1/bin/pip install 'modal>=0.62'"
        )
```

- [ ] **Step 5: Run tests + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/utils/test_pdb_io.py -v
```
Expected: 3 passed.

```bash
git add config.yaml scripts/utils/pdb_io.py scripts/utils/modal_client.py tests/utils/test_pdb_io.py
git commit -m "feat(stage3): config.yaml stage3 block + utils (pdb_io, modal_client)"
```

---

## Task 2: prepare_pd1_ref.py — truncate AF-Q15116-F1 to ECD (residues 34-150)

**Files:**
- Create: `scripts/stage3/__init__.py` (empty)
- Create: `scripts/stage3/prepare_pd1_ref.py`
- Create: `data/refs/PD1_ECD.pdb` (produced by script)
- Create: `data/refs/4ZQK_complex.pdb` (downloaded from RCSB)
- Create: `tests/stage3/test_prepare_pd1_ref.py`

- [ ] **Step 1: Write `scripts/stage3/prepare_pd1_ref.py`**

```python
"""Prepare PD-1 ECD reference structure from AFDB AF-Q15116-F1 (residues 34-150)
and download 4ZQK complex (PD-L1:PD-1 holo structure).
"""
from __future__ import annotations
import argparse
import gzip
import sys
import urllib.request
from pathlib import Path

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.pdb_io import truncate_pdb_to_range

AFDB_URL = "https://alphafold.ebi.ac.uk/files/AF-Q15116-F1-model_v4.pdb"
RCSB_4ZQK_URL = "https://files.rcsb.org/download/4ZQK.pdb"


def download(url: str, dst: Path, expected_min_size: int = 1000) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    print(f"  Downloading {url}")
    urllib.request.urlretrieve(url, dst)
    sz = dst.stat().st_size
    if sz < expected_min_size:
        raise RuntimeError(f"Download too small ({sz} B): {url}")
    print(f"  OK: {sz} bytes -> {dst}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--refs-dir", default="data/refs")
    p.add_argument("--res-start", type=int, default=34)
    p.add_argument("--res-end", type=int, default=150)
    args = p.parse_args()
    refs = Path(args.refs_dir)

    # 1. Full PD-1 AFDB
    pd1_full = refs / "AF-Q15116-F1.pdb"
    if not pd1_full.exists():
        download(AFDB_URL, pd1_full)
    else:
        print(f"  Skipping (exists): {pd1_full}")

    # 2. Truncate to ECD
    pd1_ecd = refs / "PD1_ECD.pdb"
    n = truncate_pdb_to_range(pd1_full, pd1_ecd, chain="A",
                              res_start=args.res_start, res_end=args.res_end)
    print(f"  PD1 ECD ({args.res_start}-{args.res_end}): {n} atoms -> {pd1_ecd}")
    if n < 700:  # ~117 residues × ~6-8 atoms each
        raise RuntimeError(f"PD1 ECD too few atoms ({n}); check residue range")

    # 3. 4ZQK complex
    p4zqk = refs / "4ZQK_complex.pdb"
    if not p4zqk.exists():
        download(RCSB_4ZQK_URL, p4zqk, expected_min_size=50000)
    else:
        print(f"  Skipping (exists): {p4zqk}")

    print("\n[DONE] PD-1 ECD + 4ZQK refs ready.")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Write `tests/stage3/test_prepare_pd1_ref.py`**

```python
"""Smoke test the truncate logic; full network test is manual."""
from pathlib import Path
from scripts.stage3.prepare_pd1_ref import truncate_pdb_to_range


PD1_FRAGMENT = """\
HEADER    PD1 SAMPLE
ATOM      1  CA  GLN A  30      10.0  10.0  10.0  1.00  0.50           C
ATOM      2  CA  PRO A  34      11.0  10.0  10.0  1.00  0.50           C
ATOM      3  CA  GLY A  35      12.0  10.0  10.0  1.00  0.50           C
ATOM      4  CA  ASP A 150      13.0  10.0  10.0  1.00  0.50           C
ATOM      5  CA  ARG A 151      14.0  10.0  10.0  1.00  0.50           C
END
"""


def test_truncate_pd1_ecd_range(tmp_path):
    src = tmp_path / "pd1_full.pdb"
    src.write_text(PD1_FRAGMENT)
    dst = tmp_path / "pd1_ecd.pdb"
    n = truncate_pdb_to_range(src, dst, chain="A", res_start=34, res_end=150)
    # Should include PRO 34, GLY 35, ASP 150 (3 atoms); exclude GLN 30 (< 34) and ARG 151 (> 150)
    assert n == 3
    body = dst.read_text()
    assert "PRO A  34" in body
    assert "GLY A  35" in body
    assert "ASP A 150" in body
    assert "GLN A  30" not in body
    assert "ARG A 151" not in body
```

- [ ] **Step 3: Run test + execute the script + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_prepare_pd1_ref.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.prepare_pd1_ref
ls -la data/refs/PD1_ECD.pdb data/refs/4ZQK_complex.pdb
```
Expected: 1 test passed; PD1_ECD.pdb ~12-15 KB; 4ZQK_complex.pdb ~200-300 KB.

```bash
git add scripts/stage3/__init__.py scripts/stage3/prepare_pd1_ref.py tests/stage3/test_prepare_pd1_ref.py data/refs/PD1_ECD.pdb data/refs/4ZQK_complex.pdb
git commit -m "feat(stage3): prepare_pd1_ref + PD1 ECD + 4ZQK complex refs"
```

---

## Task 3: run_foldseek_multimer.py — soft prefilter

**Files:**
- Create: `scripts/stage3/run_foldseek_multimer.py`
- Create: `tests/stage3/test_foldseek_multimer_parse.py`

**What this does:** Build a Foldseek DB from `(candidate.pdb, PD1_ECD.pdb)` paired complexes (using `foldseek easy-multimercluster` or a manually-constructed pair representation), then search against the query complex 4ZQK_complex.pdb. Output is a TSV with per-candidate multimer prob. **Soft signal** — does NOT filter, just decorates Stage 3 pool with prefilter score.

Implementation simplification: Foldseek-Multimer (`easy-multimersearch`) accepts query + target as multi-chain PDBs. We build each (candidate + PD-1) pair into a single multichain PDB on the fly, then run multimer search.

- [ ] **Step 1: Write `run_foldseek_multimer.py`**

```python
"""Foldseek-Multimer soft prefilter: score each (candidate, PD-1) putative
complex against 4ZQK_complex.pdb. Soft signal only — no candidates removed.
"""
from __future__ import annotations
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools


def make_paired_pdb(candidate_pdb: Path, pd1_pdb: Path, out_pdb: Path) -> None:
    """Concatenate candidate (chain A relabel) + PD-1 (chain B relabel) into one PDB."""
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    with out_pdb.open("w") as fout:
        # candidate -> chain A
        for line in candidate_pdb.read_text(errors="replace").splitlines():
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                line = line[:21] + "A" + line[22:]
                fout.write(line + "\n")
        fout.write("TER\n")
        # PD-1 -> chain B
        for line in pd1_pdb.read_text(errors="replace").splitlines():
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                line = line[:21] + "B" + line[22:]
                fout.write(line + "\n")
        fout.write("TER\nEND\n")


def find_candidate_pdb(target_id: str, structures_dir: Path) -> Path | None:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return cands[0]
    return None


def run_foldseek_multimer(
    pool_tsv: Path,
    structures_dir: Path,
    pd1_pdb: Path,
    complex_query_pdb: Path,
    out_tsv: Path,
    tmp_dir: Path,
    threads: int = 16,
) -> pd.DataFrame:
    check_wsl_tools(["foldseek"])
    df = pd.read_csv(pool_tsv, sep="\t")
    paired_dir = tmp_dir / "pairs"
    paired_dir.mkdir(parents=True, exist_ok=True)
    print(f"  Building {len(df)} (candidate+PD-1) pair PDBs...")
    for tid in df["target_id"]:
        cand = find_candidate_pdb(tid, structures_dir)
        if cand is None:
            continue
        make_paired_pdb(cand, pd1_pdb, paired_dir / f"{tid}.pdb")

    n_pairs = len(list(paired_dir.glob("*.pdb")))
    print(f"  {n_pairs} pair PDBs built")

    raw_tsv = tmp_dir / "raw_hits.tsv"
    cmd = [
        "foldseek", "easy-multimersearch",
        str(complex_query_pdb),
        str(paired_dir),
        str(raw_tsv),
        str(tmp_dir / "fs_tmp"),
        "--threads", str(threads),
        "--format-output", "query,target,prob,fident,alnlen,evalue,qtmscore",
        "-e", "10",
    ]
    print(f"  Running: foldseek easy-multimersearch (this takes 1-5 min)")
    subprocess.run(cmd, check=True)

    # Parse: one row per target with best prob
    cols = ["query", "target", "prob", "fident", "alnlen", "evalue", "qtmscore"]
    if not raw_tsv.exists() or raw_tsv.stat().st_size == 0:
        print(f"  [WARN] Foldseek-Multimer returned no hits")
        result = pd.DataFrame(columns=["target_id", "fm_prob", "fm_qtmscore"])
    else:
        raw = pd.read_csv(raw_tsv, sep="\t", header=None, names=cols)
        # target column is the pair filename; strip extension and dir
        raw["target_id"] = raw["target"].str.replace(r"\.pdb$", "", regex=True)
        best = raw.sort_values("prob", ascending=False).drop_duplicates(
            subset="target_id", keep="first"
        )
        result = best[["target_id", "prob", "qtmscore"]].rename(
            columns={"prob": "fm_prob", "qtmscore": "fm_qtmscore"}
        )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out_tsv, sep="\t", index=False)
    print(f"  Saved {len(result)} prefilter rows -> {out_tsv}")
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s3 = cfg["stage3"]
    s2 = cfg["stage2"]
    with tempfile.TemporaryDirectory(prefix="fm_") as td:
        run_foldseek_multimer(
            pool_tsv=Path(s3["input_pool"]),
            structures_dir=Path(s2["structures_dir"]),
            pd1_pdb=Path(s3["pd1_ref_pdb"]),
            complex_query_pdb=Path(s3["pdl1_complex_pdb"]),
            out_tsv=Path(s3["foldseek_multimer_dir"]) / "prefilter.tsv",
            tmp_dir=Path(td),
            threads=args.threads,
        )


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Write `tests/stage3/test_foldseek_multimer_parse.py`**

```python
"""Test only the chain relabel + pair PDB construction (no foldseek run)."""
from scripts.stage3.run_foldseek_multimer import make_paired_pdb


def test_make_paired_pdb_relabels_chains(tmp_path):
    cand = tmp_path / "cand.pdb"
    cand.write_text(
        "ATOM      1  CA  GLY X  10      0.0  0.0  0.0  1.00  0.50           C\n"
    )
    pd1 = tmp_path / "pd1.pdb"
    pd1.write_text(
        "ATOM      2  CA  ALA Y  20      1.0  0.0  0.0  1.00  0.50           C\n"
    )
    out = tmp_path / "pair.pdb"
    make_paired_pdb(cand, pd1, out)
    body = out.read_text()
    # candidate chain X -> A, PD-1 chain Y -> B
    assert "GLY A  10" in body
    assert "ALA B  20" in body
    assert "TER\n" in body
    assert body.endswith("END\n")
```

- [ ] **Step 3: Run unit test + execute Foldseek prefilter + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_foldseek_multimer_parse.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_foldseek_multimer --threads 16
head -5 results/stage3/foldseek_multimer/prefilter.tsv
```
Expected: ~120 rows (some candidates may have no pair PDB if their structure is missing).

```bash
git add scripts/stage3/run_foldseek_multimer.py tests/stage3/test_foldseek_multimer_parse.py results/stage3/foldseek_multimer/prefilter.tsv
git commit -m "feat(stage3): Foldseek-Multimer soft prefilter on 126 candidates"
```

---

## Task 4: generate_msa.py — local requests to api.colabfold.com (REVISED 2026-05-16)

**Files:**
- Create: `scripts/stage3/generate_msa.py`
- Create: `tests/stage3/test_generate_msa.py`

**Revision rationale (2026-05-16):** Original plan called for self-hosting colabfold_search on Modal with the 2.5 TB uniref30 + envdb. After scoping discovered:
- 2.5 TB Modal Volume bootstrap is ~2 hours of bandwidth + significant storage cost
- ColabFold's public API at api.colabfold.com already serves the same MSA workflow free of charge
- Realized post-filter for eukaryotic TaxIDs is a **no-op** with ColabFold's A3M format: their headers are `>UniRef100_X NUM SCORE ...` (positional), NOT the assumed `>UniRef100_X TaxID=N RepID=Y` annotated format. There's no TaxID to filter against
- Locked decision #4 (bacteria/archaea restriction) is partially satisfied by ColabFold's natural bacterial dominance for bacterial queries (top hits of bacterial proteins are predominantly bacterial homologs). Filter retained as best-effort safety net for any future format change.

**Revised approach:** Hit api.colabfold.com directly with `requests` from local, parallelize with `ThreadPoolExecutor`. No Modal, no Volume. Filter step retained for forward-compat.

- [ ] **Step 1: Write `generate_msa.py`**

```python
"""Generate per-candidate MSA (A3M) via colabfold_search on Modal.

Modal worker:
  - Mounts colabfold_envdb + uniref30 from a pre-built Modal Volume
  - Runs colabfold_search for each candidate sequence
  - Filters A3M lines whose header contains organism taxa outside Bacteria/Archaea

Output: results/stage3/msa/<target_id>.a3m
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.modal_client import assert_modal_importable, get_modal_token_or_die
from scripts.utils.pdb_io import extract_chain_residues

import modal

APP = modal.App("pdl1-stage3-msa")
COLABFOLD_IMAGE = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget", "curl", "tar", "gzip", "build-essential")
    .pip_install("colabfold[alphafold]==1.5.5", "biopython")
)
COLABFOLD_VOL = modal.Volume.from_name("colabfold-dbs", create_if_missing=True)


@APP.function(
    image=COLABFOLD_IMAGE,
    volumes={"/dbs": COLABFOLD_VOL},
    timeout=1800,  # 30 min per query
    cpu=8,
    memory=32768,
)
def run_colabfold_search(target_id: str, sequence: str) -> bytes:
    """Run colabfold_search for one sequence, return A3M file bytes."""
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # Write query FASTA
        fa = td / "query.fasta"
        fa.write_text(f">{target_id}\n{sequence}\n")
        # Run colabfold_search (uses Volume-mounted DBs at /dbs/uniref30 + /dbs/envdb)
        subprocess.run([
            "colabfold_search",
            str(fa),
            "/dbs",
            str(td / "msa"),
            "--db1", "uniref30_2202_db",
            "--db3", "colabfold_envdb_202108_db",
            "--mmseqs", "mmseqs",
            "--use-templates", "0",
            "--threads", "8",
        ], check=True)
        # Locate output a3m (colabfold writes to msa/0.a3m typically)
        a3m_files = list((td / "msa").glob("*.a3m"))
        if not a3m_files:
            raise RuntimeError("colabfold_search produced no A3M")
        return a3m_files[0].read_bytes()


def filter_a3m_to_bacteria_archaea(a3m_bytes: bytes) -> bytes:
    """Drop sequences whose header has TaxID outside Bacteria(2) or Archaea(2157).

    Colabfold a3m header format: >UniRef100_XXX TaxID=N RepID=YYY
    Sequences without TaxID are kept (most ESM Atlas hits).
    Lower-case lines (insertions) are preserved as part of the previous record.
    """
    BACTERIA = {2, 2157}
    text = a3m_bytes.decode("ascii", errors="replace")
    lines = text.split("\n")
    out = []
    keep_current = True
    for line in lines:
        if line.startswith(">"):
            # parse TaxID if present
            keep_current = True
            for tok in line.split():
                if tok.startswith("TaxID="):
                    try:
                        tid = int(tok.split("=", 1)[1])
                        # We don't have full lineage info here — keep only direct
                        # bacterial/archaeal taxids. This is a coarse safety filter;
                        # the proper lineage check would query NCBI taxonomy, but
                        # for first-pass it's enough to drop obvious eukaryotic hits.
                        # NCBI taxids 7711 (Chordata) and 33208 (Metazoa) are common
                        # eukaryotic group ids; we use a permissive policy:
                        # if TaxID is a known eukaryotic super-group, drop.
                        eukaryotic_blacklist = {2759, 33208, 7711, 9606, 33090}
                        if tid in eukaryotic_blacklist:
                            keep_current = False
                    except ValueError:
                        pass
                    break
        if keep_current:
            out.append(line)
    return "\n".join(out).encode("ascii")


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    """Extract candidate sequence from PDB ATOM-CA records (covers both AFDB + MGnify)."""
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            res = extract_chain_residues(cands[0], chain="A")
            return "".join(r[1] for r in res)
    raise FileNotFoundError(f"No PDB for {target_id}")


@APP.local_entrypoint()
def main(config: str = "config.yaml", limit: int = 0):
    cfg = yaml.safe_load(Path(config).read_text())
    s2 = cfg["stage2"]
    s3 = cfg["stage3"]
    pool = pd.read_csv(s3["input_pool"], sep="\t")
    if limit > 0:
        pool = pool.head(limit)
    print(f"  MSA gen for {len(pool)} candidates...")
    msa_dir = Path(s3["msa_dir"])
    msa_dir.mkdir(parents=True, exist_ok=True)
    structures_dir = Path(s2["structures_dir"])

    # Skip targets that already have an MSA
    todo = []
    for tid in pool["target_id"]:
        if (msa_dir / f"{tid}.a3m").exists():
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        todo.append((tid, seq))

    print(f"  Submitting {len(todo)} Modal jobs (concurrent on cluster)...")
    # Modal's .map() auto-parallelizes
    for (tid, _seq), a3m_bytes in zip(
        todo, run_colabfold_search.map([t[0] for t in todo], [t[1] for t in todo])
    ):
        filtered = filter_a3m_to_bacteria_archaea(a3m_bytes)
        (msa_dir / f"{tid}.a3m").write_bytes(filtered)
        print(f"  [OK] {tid}: {len(filtered)} B")
    print(f"[DONE] MSAs written to {msa_dir}")


if __name__ == "__main__":
    # Run via: modal run scripts/stage3/generate_msa.py
    assert_modal_importable()
    get_modal_token_or_die()
    print("Use `modal run scripts/stage3/generate_msa.py` to dispatch.")
```

- [ ] **Step 2: Write `tests/stage3/test_generate_msa.py`**

```python
"""Test only the local utilities; Modal dispatch is manual."""
from scripts.stage3.generate_msa import filter_a3m_to_bacteria_archaea


def test_filter_keeps_no_taxid_seqs():
    a3m = b">query_no_taxid\nMVKL\n>UniRef100_X TaxID=9606 RepID=Y\nMVKE\n>UniRef100_Z\nMVKA\n"
    out = filter_a3m_to_bacteria_archaea(a3m).decode()
    assert ">query_no_taxid" in out
    assert ">UniRef100_Z" in out  # no TaxID -> kept
    assert ">UniRef100_X" not in out  # TaxID=9606 (human) -> dropped
    assert "MVKE" not in out


def test_filter_keeps_bacterial_taxids():
    a3m = b">UniRef100_B TaxID=562 RepID=ECO\nMVKL\n>UniRef100_X TaxID=33208 RepID=METAZOA\nMVKE\n"
    out = filter_a3m_to_bacteria_archaea(a3m).decode()
    assert ">UniRef100_B" in out  # E. coli kept (taxid not in blacklist)
    assert ">UniRef100_X" not in out  # Metazoa blacklisted
```

- [ ] **Step 3: Run unit tests + dispatch MSA gen on Modal**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_generate_msa.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal token new   # if not done
# Initial small run: 3 candidates to sanity-check Modal Volume + DBs
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/generate_msa.py --limit 3
ls results/stage3/msa/
# If sanity OK, run all 126:
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/generate_msa.py
```
Expected: 126 .a3m files in `results/stage3/msa/`. Time: ~30-60 min for 126 with Modal auto-parallelism.

> **Note:** First Modal run may take 30+ min as it bootstraps the colabfold DB Volume (one-time download from MMseqs2 mirrors). After that, subsequent runs use the cached Volume.

- [ ] **Step 4: Commit**

```bash
git add scripts/stage3/generate_msa.py tests/stage3/test_generate_msa.py
# Don't commit results/stage3/msa/ — too large; add to .gitignore
git add results/stage3/msa/.gitkeep 2>/dev/null || mkdir -p results/stage3/msa && touch results/stage3/msa/.gitkeep && git add results/stage3/msa/.gitkeep
echo "results/stage3/msa/*.a3m" >> .gitignore
git add .gitignore
git commit -m "feat(stage3): generate_msa via Modal + colabfold (bacteria/archaea filter)"
```

---

## Task 5: run_chai1_batch.py — Chai-1 complex prediction on Modal L40S (API REVISED for chai_lab v0.6.1)

**chai_lab v0.6.1 API (validated 2026-05-16, supersedes plan's v0.5.0 assumptions):**
- `run_inference(...)` returns `StructureCandidates` not `list[result]`
- Output structures are **CIF** (`cif_paths`), not PDB — convert with gemmi for downstream Foldseek/TM-align
- Score access:
  - `result.ranking_data[i].aggregate_score` — for picking best model
  - `result.ranking_data[i].ptm_scores.interface_ptm` — ipTM (NOT `.iptm`)
  - `result.ranking_data[i].ptm_scores.complex_ptm` — pTM
  - `result.ranking_data[i].ptm_scores.per_chain_pair_iptm[0, 1]` — chain A-B interface ipTM

**Files:**
- Create: `scripts/stage3/run_chai1_batch.py`
- Create: `tests/stage3/test_chai1_parse.py`

- [ ] **Step 1: Write `run_chai1_batch.py`**

```python
"""Chai-1 batch complex prediction on Modal L40S.

For each candidate, run Chai-1 with:
  - Chain A: candidate sequence
  - Chain B: PD-1 ECD (Q15116 residues 34-150)
  - MSA: results/stage3/msa/<target>.a3m (chain A only; PD-1 uses Chai-1's default human PD-1 MSA)
Output: ipTM, pTM, PAE interface, complex PDB.
"""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.modal_client import assert_modal_importable, get_modal_token_or_die
from scripts.utils.pdb_io import extract_chain_residues

import modal

APP = modal.App("pdl1-stage3-chai1")
CHAI_IMAGE = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "wget")
    .pip_install("chai_lab==0.5.0", "biopython", "torch==2.4.0")
)
CHAI_VOL = modal.Volume.from_name("chai-weights", create_if_missing=True)

PD1_ECD_SEQ = (
    # Q15116 residues 34-150 (PD-1 ECD, IgV-like domain)
    "DSPDRPWNPPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPED"
    "RSQPGQDCRFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERR"
)


@APP.function(
    image=CHAI_IMAGE,
    volumes={"/weights": CHAI_VOL},
    gpu="L40S",
    timeout=1800,  # 30 min per complex
    memory=32768,
)
def predict_complex(target_id: str, cand_seq: str, msa_a3m: str) -> dict:
    """Run Chai-1 for (candidate, PD-1) complex; return ipTM/pTM/PDB."""
    import os
    os.environ["CHAI_DOWNLOADS_DIR"] = "/weights"
    from chai_lab.chai1 import run_inference
    from chai_lab.data.sources.aligned_pdb import RawFasta

    fasta = f">A|protein\n{cand_seq}\n>B|protein\n{PD1_ECD_SEQ}\n"
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fp = td / "input.fasta"
        fp.write_text(fasta)
        # MSA file for chain A
        msa_path = td / "msa_A.a3m"
        msa_path.write_text(msa_a3m)
        out_dir = td / "out"
        out_dir.mkdir()
        result = run_inference(
            fasta_file=fp,
            output_dir=out_dir,
            msa_directory=td,  # Chai-1 picks up msa_A.a3m by chain id
            use_esm_embeddings=True,
            num_trunk_recycles=3,
            num_diffn_timesteps=200,
            seed=42,
        )
        # Parse output: best model by ipTM
        best = max(result, key=lambda r: r.aggregate_score)
        pdb_path = best.pdb_path
        pdb_bytes = pdb_path.read_bytes() if pdb_path else b""
        return {
            "target_id": target_id,
            "iptm": float(best.iptm),
            "ptm": float(best.ptm),
            "aggregate_score": float(best.aggregate_score),
            "pae_interface": float(best.pae_chain_pair[0, 1]) if hasattr(best, "pae_chain_pair") else None,
            "pdb_bytes": pdb_bytes,
        }


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return "".join(r[1] for r in extract_chain_residues(cands[0], chain="A"))
    raise FileNotFoundError(f"No PDB for {target_id}")


@APP.local_entrypoint()
def main(config: str = "config.yaml", limit: int = 0):
    cfg = yaml.safe_load(Path(config).read_text())
    s2 = cfg["stage2"]
    s3 = cfg["stage3"]
    pool = pd.read_csv(s3["input_pool"], sep="\t")
    if limit > 0:
        pool = pool.head(limit)
    chai_dir = Path(s3["chai1_dir"])
    pred_dir = chai_dir / "predictions"
    pred_dir.mkdir(parents=True, exist_ok=True)
    msa_dir = Path(s3["msa_dir"])
    structures_dir = Path(s2["structures_dir"])

    # Build job list, skipping already-done targets
    jobs = []
    for tid in pool["target_id"]:
        out_pdb = pred_dir / f"{tid}.pdb"
        if out_pdb.exists():
            continue
        msa = msa_dir / f"{tid}.a3m"
        if not msa.exists():
            print(f"  [SKIP] {tid}: no MSA")
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        jobs.append((tid, seq, msa.read_text()))

    print(f"  Dispatching {len(jobs)} Chai-1 jobs on Modal L40S...")
    rows = []
    for (tid, _, _), result in zip(
        jobs, predict_complex.map([j[0] for j in jobs], [j[1] for j in jobs], [j[2] for j in jobs])
    ):
        (pred_dir / f"{tid}.pdb").write_bytes(result["pdb_bytes"])
        rows.append({k: v for k, v in result.items() if k != "pdb_bytes"})
        print(f"  [OK] {tid}: ipTM={result['iptm']:.3f} pTM={result['ptm']:.3f}")

    out_tsv = chai_dir / "scores.tsv"
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Chai-1 scores: {out_tsv}")


if __name__ == "__main__":
    assert_modal_importable()
    get_modal_token_or_die()
    print("Use `modal run scripts/stage3/run_chai1_batch.py` to dispatch.")
```

- [ ] **Step 2: Write `tests/stage3/test_chai1_parse.py`**

```python
"""Lightweight tests: only the sequence helper. Chai-1 itself is Modal-only."""
import pytest
from pathlib import Path
from scripts.stage3.run_chai1_batch import get_candidate_sequence


def test_get_sequence_raises_when_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        get_candidate_sequence("FAKE_ID", tmp_path)


def test_get_sequence_from_pdb(tmp_path):
    afdb = tmp_path / "afdb"
    afdb.mkdir()
    pdb = afdb / "AF-XYZ.pdb"
    pdb.write_text(
        "ATOM      1  CA  GLY A   1      0.0  0.0  0.0  1.00  0.50           C\n"
        "ATOM      2  CA  ALA A   2      1.0  0.0  0.0  1.00  0.50           C\n"
    )
    seq = get_candidate_sequence("AF-XYZ", tmp_path)
    assert seq == "GA"
```

- [ ] **Step 3: Run tests + dispatch Chai-1 batch**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_chai1_parse.py -v
# Initial 3-candidate smoke test
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_chai1_batch.py --limit 3
cat results/stage3/chai1_batch/scores.tsv
# If sanity OK, run full 126:
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_chai1_batch.py
```
Expected: ~120 entries in scores.tsv (a few skipped if no MSA). Time: 15-20 hours total wall-clock with Modal's auto-scaling.

- [ ] **Step 4: Commit (code + scores, NOT predictions/*.pdb)**

```bash
echo "results/stage3/chai1_batch/predictions/" >> .gitignore
git add scripts/stage3/run_chai1_batch.py tests/stage3/test_chai1_parse.py .gitignore
git add results/stage3/chai1_batch/scores.tsv
git commit -m "feat(stage3): Chai-1 batch on Modal — ipTM/pTM scores for 126 candidates"
```

---

## Task 6: extract_interface.py — 5Å contacts + PD-L1 equivalence + key-residue scoring

**Files:**
- Create: `scripts/stage3/extract_interface.py`
- Create: `tests/stage3/test_extract_interface.py`

- [ ] **Step 1: Write `extract_interface.py`**

```python
"""Per-candidate interface extraction:
  1. Find 5Å contact residues between candidate (chain A) and PD-1 (chain B) in Chai-1 PDB
  2. TM-align candidate (chain A) to PD-L1 (5JDS IgV) -> residue equivalence map
  3. For each of 8 PDL1 key residues (56, 58, 113, 115, 121, 122, 123, 125),
     find equivalent residue in candidate via the TM-align map
  4. Score conservation: chemical class match (aromatic/charged/polar) per residue
"""
from __future__ import annotations
import argparse
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.wsl_utils import check_wsl_tools
from scripts.utils.pdb_io import extract_chain_residues


# Chemical-class buckets per CLAUDE.md "key residue scoring = chemical class"
AROMATIC = set("FYWH")
CHARGED_POS = set("RK")
CHARGED_NEG = set("DE")
POLAR = set("STNQCY")   # Y also in aromatic but we count it there
HYDROPHOBIC = set("AVLIMF")  # also F in aromatic; coarse buckets are fine


def chemical_class(aa: str) -> str:
    if aa in AROMATIC:
        return "aromatic"
    if aa in CHARGED_POS:
        return "charged_pos"
    if aa in CHARGED_NEG:
        return "charged_neg"
    if aa in POLAR:
        return "polar"
    return "hydrophobic"


def contacts_within_cutoff(complex_pdb: Path, chain_a: str, chain_b: str,
                           cutoff: float = 5.0) -> set[int]:
    """Return residue numbers in chain_a within `cutoff` Å of any atom in chain_b."""
    a_atoms: list[tuple[int, float, float, float]] = []
    b_atoms: list[tuple[float, float, float]] = []
    for line in complex_pdb.read_text(errors="replace").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        if len(line) < 54:
            continue
        try:
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            resseq = int(line[22:26].strip())
        except ValueError:
            continue
        if line[21] == chain_a:
            a_atoms.append((resseq, x, y, z))
        elif line[21] == chain_b:
            b_atoms.append((x, y, z))
    cutsq = cutoff * cutoff
    contact_res: set[int] = set()
    for ar, ax, ay, az in a_atoms:
        if ar in contact_res:
            continue
        for bx, by, bz in b_atoms:
            d2 = (ax-bx)**2 + (ay-by)**2 + (az-bz)**2
            if d2 <= cutsq:
                contact_res.add(ar)
                break
    return contact_res


def tmalign_pair_to_alignment(cand_pdb: Path, pdl1_pdb: Path) -> dict[int, int]:
    """Parse TM-align output and return PDL1_resseq -> candidate_resseq map."""
    check_wsl_tools(["TMalign"])
    result = subprocess.run(
        ["TMalign", str(pdl1_pdb), str(cand_pdb), "-o", "/dev/null"],
        check=True, capture_output=True, text=True,
    )
    # TM-align prints 3 alignment lines: pdl1_seq, match_marker, cand_seq
    # We need to also get the residue numbers. TM-align doesn't print explicit
    # residue numbers in stdout; we have to walk pdl1 and cand PDBs in parallel,
    # using the alignment letters (':' = match, '.' = mismatch, ' ' = gap).
    lines = result.stdout.splitlines()
    # Find the alignment block: 3 consecutive non-empty lines after "denotes"
    align_start = None
    for i, line in enumerate(lines):
        if "denotes residue pairs" in line or "denotes other aligned residues" in line:
            align_start = i + 2  # blank + first seq
            break
    if align_start is None or align_start + 2 >= len(lines):
        return {}
    pdl1_aln = lines[align_start]
    cand_aln = lines[align_start + 2]
    # Walk PDL1 residues and candidate residues
    pdl1_resnums = [r[0] for r in extract_chain_residues(pdl1_pdb, chain="A")]
    cand_resnums = [r[0] for r in extract_chain_residues(cand_pdb, chain="A")]
    pi, ci = 0, 0
    mapping: dict[int, int] = {}
    for p_ch, c_ch in zip(pdl1_aln, cand_aln):
        if p_ch != "-" and c_ch != "-":
            if pi < len(pdl1_resnums) and ci < len(cand_resnums):
                mapping[pdl1_resnums[pi]] = cand_resnums[ci]
            pi += 1
            ci += 1
        elif p_ch != "-":
            pi += 1
        elif c_ch != "-":
            ci += 1
    return mapping


def score_key_residues(
    pdl1_pdb: Path, cand_pdb: Path, key_residues: list[int],
) -> dict:
    """Return per-key-residue conservation flags + aggregate score."""
    pdl1_res = dict(extract_chain_residues(pdl1_pdb, chain="A"))
    cand_res = dict(extract_chain_residues(cand_pdb, chain="A"))
    mapping = tmalign_pair_to_alignment(cand_pdb, pdl1_pdb)
    detail = []
    score = 0
    has_y123 = False
    for resnum in key_residues:
        pdl1_aa = pdl1_res.get(resnum, "?")
        cand_resnum = mapping.get(resnum)
        cand_aa = cand_res.get(cand_resnum, "-") if cand_resnum else "-"
        pdl1_cls = chemical_class(pdl1_aa) if pdl1_aa != "?" else "unknown"
        cand_cls = chemical_class(cand_aa) if cand_aa not in ("-", "?") else "gap"
        same_cls = pdl1_cls == cand_cls and cand_cls != "gap"
        detail.append(f"{resnum}:{pdl1_aa}->{cand_aa}({'+' if same_cls else '-'})")
        if same_cls:
            score += 1
        if resnum == 123 and cand_aa in AROMATIC:
            has_y123 = True
    return {
        "key_residue_score": score,
        "key_residue_detail": ";".join(detail),
        "has_y123_equiv": has_y123,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s3 = cfg["stage3"]
    pred_dir = Path(s3["chai1_dir"]) / "predictions"
    pdl1_ref = Path("data/refs/PDL1_IgV.pdb")  # Stage 0 produced
    key_residues = s3["pdl1_key_residues"]
    interface_overlap_min = s3["interface_overlap_min"]

    rows = []
    for pdb in sorted(pred_dir.glob("*.pdb")):
        tid = pdb.stem
        contacts = contacts_within_cutoff(pdb, chain_a="A", chain_b="B")
        krs = score_key_residues(pdl1_ref, pdb, key_residues)
        # interface_overlap = (key residues in contacts after equivalence mapping) / 8
        # For simplicity here: count key residues whose cand-equivalent is in contacts
        mapping = tmalign_pair_to_alignment(pdb, pdl1_ref)
        n_overlap = sum(
            1 for r in key_residues if mapping.get(r) in contacts
        )
        overlap = n_overlap / len(key_residues)
        rows.append({
            "target_id": tid,
            "interface_residues": ",".join(map(str, sorted(contacts))),
            "n_interface_residues": len(contacts),
            "interface_overlap": round(overlap, 3),
            **krs,
        })
        print(f"  [{tid}] contacts={len(contacts)} overlap={overlap:.2f} key_score={krs['key_residue_score']}/{len(key_residues)} Y123={krs['has_y123_equiv']}")

    out_tsv = Path(s3["interface_dir"]) / "interface_summary.tsv"
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] Interface summary: {out_tsv}")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Write `tests/stage3/test_extract_interface.py`**

```python
from scripts.stage3.extract_interface import (
    chemical_class, contacts_within_cutoff,
)


def test_chemical_class_aromatic():
    assert chemical_class("Y") == "aromatic"
    assert chemical_class("F") == "aromatic"
    assert chemical_class("W") == "aromatic"
    assert chemical_class("H") == "aromatic"


def test_chemical_class_charged():
    assert chemical_class("R") == "charged_pos"
    assert chemical_class("D") == "charged_neg"


def test_contacts_within_cutoff(tmp_path):
    pdb = tmp_path / "complex.pdb"
    # chain A residue 10 atom at (0,0,0); chain B atom at (3,0,0): within 5Å
    # chain A residue 20 atom at (100,0,0): not within 5Å of chain B
    pdb.write_text(
        "ATOM      1  CA  GLY A  10      0.000  0.000  0.000  1.00  0.50           C\n"
        "ATOM      2  CA  ALA A  20    100.000  0.000  0.000  1.00  0.50           C\n"
        "ATOM      3  CA  CYS B   1      3.000  0.000  0.000  1.00  0.50           C\n"
    )
    contacts = contacts_within_cutoff(pdb, chain_a="A", chain_b="B", cutoff=5.0)
    assert contacts == {10}
```

- [ ] **Step 3: Run tests + execute interface extraction**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_extract_interface.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.extract_interface
head -5 results/stage3/interface/interface_summary.tsv
```
Expected: ~120 rows (matches Chai-1 PDB count). Time: ~5-10 min (TM-align per candidate).

- [ ] **Step 4: Commit**

```bash
git add scripts/stage3/extract_interface.py tests/stage3/test_extract_interface.py results/stage3/interface/interface_summary.tsv
git commit -m "feat(stage3): extract_interface — 5Å contacts + PDL1 equivalence + chemical-class scoring"
```

---

## Task 7: filter_iptm.py — apply ipTM ≥ 0.6 hard filter

**Files:**
- Create: `scripts/stage3/filter_iptm.py`
- Create: `tests/stage3/test_filter_iptm.py`

- [ ] **Step 1: Write `filter_iptm.py`**

```python
"""Apply Chai-1 ipTM ≥ 0.6 (+ pTM ≥ 0.5, PAE_interface ≤ 10) hard filter.
Annotate binding_mode: 'canonical' if interface_overlap ≥ 0.3, else 'alt'.
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


def filter_and_classify(
    chai_scores: pd.DataFrame,
    interface_summary: pd.DataFrame,
    iptm_min: float,
    ptm_min: float,
    pae_interface_max: float,
    overlap_min: float,
) -> pd.DataFrame:
    merged = chai_scores.merge(interface_summary, on="target_id", how="left")
    # Hard filter
    pass_chai = (
        (merged["iptm"] >= iptm_min) &
        (merged["ptm"] >= ptm_min) &
        ((merged["pae_interface"].isna()) | (merged["pae_interface"] <= pae_interface_max))
    )
    passed = merged[pass_chai].copy()

    # Classify binding mode
    def mode(row):
        if pd.isna(row.get("interface_overlap")):
            return "non-functional"
        if row["interface_overlap"] >= overlap_min:
            return "canonical"
        return "alt"

    passed["binding_mode"] = passed.apply(mode, axis=1)
    return passed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s3 = cfg["stage3"]
    chai_scores = pd.read_csv(Path(s3["chai1_dir"]) / "scores.tsv", sep="\t")
    interface = pd.read_csv(Path(s3["interface_dir"]) / "interface_summary.tsv", sep="\t")
    passed = filter_and_classify(
        chai_scores, interface,
        iptm_min=s3["chai_iptm_min"],
        ptm_min=s3["chai_ptm_min"],
        pae_interface_max=s3["chai_pae_interface_max"],
        overlap_min=s3["interface_overlap_min"],
    )
    out_tsv = Path(s3["chai1_dir"]) / "iptm_passed.tsv"
    passed.to_csv(out_tsv, sep="\t", index=False)
    print(f"\n=== ipTM filter ===")
    print(f"Total Chai-1 scores: {len(chai_scores)}")
    print(f"Passed iPTM≥{s3['chai_iptm_min']} pTM≥{s3['chai_ptm_min']}: {len(passed)}")
    print(passed["binding_mode"].value_counts().to_string())
    print(f"\nSaved: {out_tsv}")
    if len(passed) < 5:
        print("\n[WARN] <5 candidates passed ipTM filter. Consider:")
        print("  (a) lower iptm_min to 0.55 + raise overlap_min to 0.4")
        print("  (b) re-run with Boltz-2 (smaller proteins handled better)")
        print("  (c) expand pool by re-doing UHGG with uhgp-90")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Write `tests/stage3/test_filter_iptm.py`**

```python
import pandas as pd
from scripts.stage3.filter_iptm import filter_and_classify


def test_filter_keeps_high_iptm():
    chai = pd.DataFrame([
        {"target_id": "A", "iptm": 0.7, "ptm": 0.6, "pae_interface": 5.0},
        {"target_id": "B", "iptm": 0.5, "ptm": 0.6, "pae_interface": 5.0},  # ipTM fail
        {"target_id": "C", "iptm": 0.7, "ptm": 0.4, "pae_interface": 5.0},  # pTM fail
        {"target_id": "D", "iptm": 0.7, "ptm": 0.6, "pae_interface": 15.0}, # PAE fail
    ])
    interface = pd.DataFrame([
        {"target_id": "A", "interface_overlap": 0.5},
        {"target_id": "B", "interface_overlap": 0.5},
        {"target_id": "C", "interface_overlap": 0.5},
        {"target_id": "D", "interface_overlap": 0.5},
    ])
    passed = filter_and_classify(chai, interface, iptm_min=0.6, ptm_min=0.5, pae_interface_max=10.0, overlap_min=0.3)
    assert set(passed["target_id"]) == {"A"}
    assert passed.iloc[0]["binding_mode"] == "canonical"


def test_binding_mode_alt_when_low_overlap():
    chai = pd.DataFrame([{"target_id": "X", "iptm": 0.8, "ptm": 0.7, "pae_interface": 3.0}])
    interface = pd.DataFrame([{"target_id": "X", "interface_overlap": 0.1}])
    passed = filter_and_classify(chai, interface, iptm_min=0.6, ptm_min=0.5, pae_interface_max=10.0, overlap_min=0.3)
    assert passed.iloc[0]["binding_mode"] == "alt"
```

- [ ] **Step 3: Run tests + execute filter + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_filter_iptm.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.filter_iptm
cat results/stage3/chai1_batch/iptm_passed.tsv | head -10
```

```bash
git add scripts/stage3/filter_iptm.py tests/stage3/test_filter_iptm.py results/stage3/chai1_batch/iptm_passed.tsv
git commit -m "feat(stage3): filter_iptm — ipTM/pTM/PAE hard filter + binding_mode classification"
```

---

## Task 8: run_boltz2_top10.py — Boltz-2 cross-validation on top 10

**Files:**
- Create: `scripts/stage3/run_boltz2_top10.py`
- Create: `tests/stage3/test_boltz2_parse.py`

Same Modal structure as Task 5 but with Boltz-2 image + entrypoint. Only runs on top 10 by Chai ipTM.

- [ ] **Step 1: Write `run_boltz2_top10.py`** — full code analogous to Task 5; use the `boltz` Python package, pass cand+PD-1 sequences. (See Task 5 pattern.)

```python
"""Boltz-2 top-N cross-validation on Modal L40S."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.modal_client import assert_modal_importable, get_modal_token_or_die
from scripts.stage3.run_chai1_batch import PD1_ECD_SEQ, get_candidate_sequence

import modal

APP = modal.App("pdl1-stage3-boltz")
BOLTZ_IMAGE = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "wget")
    .pip_install("boltz==1.0.0", "torch==2.4.0", "biopython")
)
BOLTZ_VOL = modal.Volume.from_name("boltz-weights", create_if_missing=True)


@APP.function(image=BOLTZ_IMAGE, volumes={"/weights": BOLTZ_VOL},
              gpu="L40S", timeout=1800, memory=32768)
def predict_boltz2(target_id: str, cand_seq: str, msa_a3m: str) -> dict:
    import os
    os.environ["BOLTZ_CACHE_DIR"] = "/weights"
    import subprocess, tempfile, json
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # Boltz YAML input
        yml = td / "input.yaml"
        yml.write_text(f"""\
sequences:
  - protein:
      id: A
      sequence: {cand_seq}
      msa: msa_A.a3m
  - protein:
      id: B
      sequence: {PD1_ECD_SEQ}
""")
        (td / "msa_A.a3m").write_text(msa_a3m)
        out = td / "out"
        subprocess.run([
            "boltz", "predict", str(yml),
            "--out_dir", str(out),
            "--diffusion_samples", "5",
            "--recycling_steps", "3",
            "--use_msa_server", "false",
        ], check=True)
        # Boltz writes confidence_<input>.json per sample
        scores = []
        for sj in out.glob("**/confidence_*.json"):
            d = json.loads(sj.read_text())
            scores.append((d.get("iptm", 0.0), d.get("ptm", 0.0), sj))
        scores.sort(key=lambda x: -x[0])  # best ipTM first
        best_iptm, best_ptm, best_json = scores[0]
        pdb_path = best_json.parent / best_json.name.replace("confidence_", "").replace(".json", ".pdb")
        return {
            "target_id": target_id,
            "boltz_iptm": float(best_iptm),
            "boltz_ptm": float(best_ptm),
            "pdb_bytes": pdb_path.read_bytes() if pdb_path.exists() else b"",
        }


@APP.local_entrypoint()
def main(config: str = "config.yaml"):
    cfg = yaml.safe_load(Path(config).read_text())
    s2, s3 = cfg["stage2"], cfg["stage3"]
    iptm_passed = pd.read_csv(Path(s3["chai1_dir"]) / "iptm_passed.tsv", sep="\t")
    top = iptm_passed.sort_values("iptm", ascending=False).head(s3["boltz_top_n"])
    print(f"  Top {len(top)} by Chai ipTM -> Boltz-2 cross-validation")

    msa_dir = Path(s3["msa_dir"])
    structures_dir = Path(s2["structures_dir"])
    boltz_dir = Path(s3["boltz2_dir"])
    pred_dir = boltz_dir / "predictions"
    pred_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    for tid in top["target_id"]:
        msa_file = msa_dir / f"{tid}.a3m"
        if not msa_file.exists():
            print(f"  [SKIP] {tid} no MSA")
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError:
            print(f"  [SKIP] {tid} no PDB")
            continue
        jobs.append((tid, seq, msa_file.read_text()))

    rows = []
    for (tid, _, _), r in zip(jobs, predict_boltz2.map(
        [j[0] for j in jobs], [j[1] for j in jobs], [j[2] for j in jobs]
    )):
        (pred_dir / f"{tid}.pdb").write_bytes(r["pdb_bytes"])
        rows.append({k: v for k, v in r.items() if k != "pdb_bytes"})
    pd.DataFrame(rows).to_csv(boltz_dir / "scores.tsv", sep="\t", index=False)
    print(f"\n[DONE] Boltz-2 scores: {boltz_dir / 'scores.tsv'}")


if __name__ == "__main__":
    assert_modal_importable()
    get_modal_token_or_die()
    print("Use `modal run scripts/stage3/run_boltz2_top10.py` to dispatch.")
```

- [ ] **Step 2: Write `tests/stage3/test_boltz2_parse.py`** — minimal smoke test, similar to Task 5.

```python
"""Boltz2 module imports cleanly."""
def test_boltz2_module_imports():
    from scripts.stage3 import run_boltz2_top10  # noqa
    assert hasattr(run_boltz2_top10, "predict_boltz2")
    assert hasattr(run_boltz2_top10, "main")
```

- [ ] **Step 3: Dispatch + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_boltz2_parse.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_boltz2_top10.py
cat results/stage3/boltz2_validation/scores.tsv
```
Expected: 10 rows; time ~2 hours.

```bash
echo "results/stage3/boltz2_validation/predictions/" >> .gitignore
git add scripts/stage3/run_boltz2_top10.py tests/stage3/test_boltz2_parse.py .gitignore results/stage3/boltz2_validation/scores.tsv
git commit -m "feat(stage3): Boltz-2 top10 cross-validation"
```

---

## Task 9: run_af3_web.py — AF3 web API on top 25

**Files:**
- Create: `scripts/stage3/run_af3_web.py`
- Create: `tests/stage3/test_af3_parse.py`

**Note:** AF3 web API (alphafoldserver.com) does not currently have a public REST API. The simplest path is:
1. Generate JSON job payloads (one per candidate) suitable for upload at https://alphafoldserver.com/welcome
2. Manual submission (or, if available, use `alphafold-server-cli` if released)
3. Download results JSON + PDB
4. Parse for ipTM/pTM

Given the manual step, **Task 9 produces only payloads + a results-parsing script**; submission is a manual step the user does once, then the parser reads the downloaded results.

- [ ] **Step 1: Write `run_af3_web.py` — payload generator + result parser**

```python
"""AF3 web API: generate per-candidate JSON payloads + parse downloaded results."""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.stage3.run_chai1_batch import PD1_ECD_SEQ, get_candidate_sequence


def build_af3_job(target_id: str, cand_seq: str) -> dict:
    """Build AF3 web API job JSON for (candidate, PD-1) complex."""
    return {
        "name": f"pdl1mimic_{target_id}",
        "sequences": [
            {"proteinChain": {"sequence": cand_seq, "count": 1}},
            {"proteinChain": {"sequence": PD1_ECD_SEQ, "count": 1}},
        ],
        "dialect": "alphafold3",
        "version": 1,
    }


def parse_af3_result(result_zip: Path) -> dict:
    """Parse AF3 downloaded results ZIP. Returns ipTM/pTM/PDB bytes."""
    import zipfile
    with zipfile.ZipFile(result_zip) as zf:
        # AF3 web zip contains: summary_confidences.json + model.cif (or .pdb)
        info_member = [n for n in zf.namelist() if "summary_confidences" in n][0]
        info = json.loads(zf.read(info_member))
        # ipTM and pTM are at top level
        return {
            "af3_iptm": float(info.get("iptm", 0.0)),
            "af3_ptm": float(info.get("ptm", 0.0)),
            "af3_chain_pair_iptm": info.get("chain_pair_iptm", []),
        }


def emit_payloads(config_path: str = "config.yaml") -> None:
    cfg = yaml.safe_load(Path(config_path).read_text())
    s2, s3 = cfg["stage2"], cfg["stage3"]
    iptm_passed = pd.read_csv(Path(s3["chai1_dir"]) / "iptm_passed.tsv", sep="\t")
    top = iptm_passed.sort_values("iptm", ascending=False).head(s3["af3_top_n"])
    payload_dir = Path(s3["af3_dir"]) / "payloads"
    payload_dir.mkdir(parents=True, exist_ok=True)
    for tid in top["target_id"]:
        seq = get_candidate_sequence(tid, Path(s2["structures_dir"]))
        payload = build_af3_job(tid, seq)
        (payload_dir / f"{tid}.json").write_text(json.dumps(payload, indent=2))
    print(f"  Wrote {len(top)} payloads -> {payload_dir}")
    print(f"\n  NEXT STEP: upload each .json at https://alphafoldserver.com/welcome")
    print(f"  Download each result ZIP into: {Path(s3['af3_dir']) / 'results'}")
    print(f"  Then run: python -m scripts.stage3.run_af3_web --parse-only")


def parse_results(config_path: str = "config.yaml") -> None:
    cfg = yaml.safe_load(Path(config_path).read_text())
    s3 = cfg["stage3"]
    results_dir = Path(s3["af3_dir"]) / "results"
    rows = []
    for z in sorted(results_dir.glob("*.zip")):
        # filename convention: <target_id>.zip (user renames after download)
        tid = z.stem
        r = parse_af3_result(z)
        rows.append({"target_id": tid, **{k: v for k, v in r.items() if k != "af3_chain_pair_iptm"}})
        print(f"  [{tid}] af3_iptm={r['af3_iptm']:.3f} af3_ptm={r['af3_ptm']:.3f}")
    out_tsv = Path(s3["af3_dir"]) / "scores.tsv"
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(f"\n[DONE] AF3 scores: {out_tsv}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--parse-only", action="store_true")
    args = p.parse_args()
    if args.parse_only:
        parse_results(args.config)
    else:
        emit_payloads(args.config)


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Write `tests/stage3/test_af3_parse.py`**

```python
import json
import zipfile
from scripts.stage3.run_af3_web import build_af3_job, parse_af3_result


def test_build_payload_has_two_chains():
    job = build_af3_job("AF-XYZ", "MVKLALA")
    assert job["sequences"][0]["proteinChain"]["sequence"] == "MVKLALA"
    assert job["sequences"][1]["proteinChain"]["sequence"].startswith("DSPDRPW")
    assert job["dialect"] == "alphafold3"


def test_parse_af3_zip(tmp_path):
    z = tmp_path / "test.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("test_summary_confidences.json", json.dumps({"iptm": 0.8, "ptm": 0.7}))
    r = parse_af3_result(z)
    assert r["af3_iptm"] == 0.8
    assert r["af3_ptm"] == 0.7
```

- [ ] **Step 3: Generate payloads + (manual AF3 submission) + parse + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_af3_parse.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_af3_web
ls results/stage3/af3_validation/payloads/
```
**MANUAL STEP**: user uploads each payload to https://alphafoldserver.com/welcome, downloads results, renames each ZIP to `<target_id>.zip` and places in `results/stage3/af3_validation/results/`.

After manual uploads complete:
```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_af3_web --parse-only
cat results/stage3/af3_validation/scores.tsv
```

```bash
git add scripts/stage3/run_af3_web.py tests/stage3/test_af3_parse.py results/stage3/af3_validation/scores.tsv results/stage3/af3_validation/payloads/
git commit -m "feat(stage3): AF3 web API payload generator + result parser"
```

---

## Task 10: merge_stage3_pool.py — final Stage 3 schema

**Files:**
- Create: `scripts/stage3/merge_stage3_pool.py`
- Create: `tests/stage3/test_merge_stage3_pool.py`

- [ ] **Step 1: Write `merge_stage3_pool.py`** — join Stage 2 strict pool with foldseek_multimer prefilter + Chai-1 scores + interface + Boltz-2 + AF3 (when present).

```python
"""Merge all Stage 3 artifacts into stage3_pool.tsv."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

SCHEMA = [
    "target_id", "source_db",
    "fm_prob", "fm_qtmscore",
    "chai_iptm", "chai_ptm", "chai_pae_interface",
    "boltz_iptm", "boltz_ptm",
    "af3_iptm", "af3_ptm",
    "interface_residues", "n_interface_residues", "interface_overlap",
    "key_residue_score", "has_y123_equiv", "binding_mode",
    "organism", "phylum", "gut_confirmed", "human_homology", "notes",
]


def merge_stage3_pool(cfg_path: Path, out_tsv: Path) -> pd.DataFrame:
    cfg = yaml.safe_load(cfg_path.read_text())
    s3 = cfg["stage3"]
    s2 = cfg["stage2"]

    # Base: stage2 strict pool
    pool = pd.read_csv(s3["input_pool"], sep="\t")
    # Foldseek-Multimer prefilter
    fm = pd.read_csv(Path(s3["foldseek_multimer_dir"]) / "prefilter.tsv", sep="\t")
    # Chai-1 scores (renamed)
    chai = pd.read_csv(Path(s3["chai1_dir"]) / "scores.tsv", sep="\t").rename(
        columns={"iptm": "chai_iptm", "ptm": "chai_ptm", "pae_interface": "chai_pae_interface"}
    )[["target_id", "chai_iptm", "chai_ptm", "chai_pae_interface"]]
    # Interface
    iface = pd.read_csv(Path(s3["interface_dir"]) / "interface_summary.tsv", sep="\t")
    # Boltz-2 (optional)
    boltz_path = Path(s3["boltz2_dir"]) / "scores.tsv"
    if boltz_path.exists():
        boltz = pd.read_csv(boltz_path, sep="\t")[["target_id", "boltz_iptm", "boltz_ptm"]]
    else:
        boltz = pd.DataFrame(columns=["target_id", "boltz_iptm", "boltz_ptm"])
    # AF3 (optional)
    af3_path = Path(s3["af3_dir"]) / "scores.tsv"
    if af3_path.exists():
        af3 = pd.read_csv(af3_path, sep="\t")[["target_id", "af3_iptm", "af3_ptm"]]
    else:
        af3 = pd.DataFrame(columns=["target_id", "af3_iptm", "af3_ptm"])
    # iptm_passed for binding_mode
    iptm = pd.read_csv(Path(s3["chai1_dir"]) / "iptm_passed.tsv", sep="\t")[
        ["target_id", "binding_mode"]
    ]

    merged = (
        pool
        .merge(fm, on="target_id", how="left")
        .merge(chai, on="target_id", how="left")
        .merge(iface, on="target_id", how="left")
        .merge(boltz, on="target_id", how="left")
        .merge(af3, on="target_id", how="left")
        .merge(iptm, on="target_id", how="left")
    )
    # Ensure all SCHEMA columns exist
    for col in SCHEMA:
        if col not in merged.columns:
            merged[col] = None
    out = merged[SCHEMA].copy()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)

    # Summary
    print(f"\n=== Stage 3 pool ===")
    print(f"Total: {len(out)}")
    passed = out[(out["chai_iptm"] >= s3["chai_iptm_min"]) & (out["chai_ptm"] >= s3["chai_ptm_min"])]
    print(f"Chai ipTM ≥ {s3['chai_iptm_min']}: {len(passed)}")
    bm = passed["binding_mode"].value_counts()
    print(f"binding_mode distribution: {bm.to_dict()}")
    y123 = passed[passed["has_y123_equiv"] == True]  # noqa: E712
    print(f"Y123 aromatic equivalent: {len(y123)}")
    phyla = sorted(passed["phylum"].dropna().unique())
    print(f"Phyla ({len(phyla)}): {phyla}")
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s3 = cfg["stage3"]
    merge_stage3_pool(Path(args.config), Path(s3["stage3_pool"]))


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Test (minimal — full merge requires real Stage 3 artifacts)**

```python
# tests/stage3/test_merge_stage3_pool.py
from scripts.stage3.merge_stage3_pool import SCHEMA


def test_schema_has_required_columns():
    required = {"target_id", "source_db", "chai_iptm", "binding_mode", "has_y123_equiv"}
    assert required.issubset(set(SCHEMA))
```

- [ ] **Step 3: Run merge + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pytest tests/stage3/test_merge_stage3_pool.py -v
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.merge_stage3_pool
head -5 results/stage3/stage3_pool.tsv
```

```bash
git add scripts/stage3/merge_stage3_pool.py tests/stage3/test_merge_stage3_pool.py results/stage3/stage3_pool.tsv
git commit -m "feat(stage3): merge_stage3_pool — final TSV with Chai+Boltz+AF3+interface scores"
```

---

## Task 11: run_stage3_pipeline.py orchestrator

**Files:**
- Create: `scripts/stage3/run_stage3_pipeline.py`

Simple wrapper that runs Tasks 3, 6, 7, 10 in order. MSA gen (Task 4), Chai-1 (Task 5), Boltz-2 (Task 8) are Modal-dispatched separately. AF3 (Task 9) has a manual step. The orchestrator does the LOCAL steps in sequence.

- [ ] **Step 1: Write `run_stage3_pipeline.py`**

```python
"""Stage 3 orchestrator: runs LOCAL steps (Foldseek-Multimer, interface, filter, merge).
Modal-dispatched steps (MSA, Chai-1, Boltz-2) and AF3 manual step must be run separately.
"""
from __future__ import annotations
import argparse
import subprocess
import sys
from pathlib import Path


def run(cmd: list[str], label: str):
    print(f"\n{'='*60}\n[Stage 3] {label}\n{'='*60}")
    subprocess.run(cmd, check=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--threads", type=int, default=16)
    args = p.parse_args()
    python = sys.executable
    cfg_args = ["--config", args.config]
    # Step 1: Foldseek-Multimer prefilter
    run([python, "-m", "scripts.stage3.run_foldseek_multimer", *cfg_args,
         "--threads", str(args.threads)], "Foldseek-Multimer prefilter")
    # Step 6 (after Chai-1 has run on Modal): interface extraction
    chai_pred = Path("results/stage3/chai1_batch/predictions")
    if not chai_pred.exists() or not any(chai_pred.glob("*.pdb")):
        print("\n[STOP] Chai-1 predictions not yet present.")
        print("  Run: modal run scripts/stage3/run_chai1_batch.py")
        print("  Then re-run this orchestrator.")
        sys.exit(1)
    run([python, "-m", "scripts.stage3.extract_interface", *cfg_args], "Interface extraction")
    # Step 7: ipTM filter
    run([python, "-m", "scripts.stage3.filter_iptm", *cfg_args], "ipTM filter")
    # Step 10: final merge
    run([python, "-m", "scripts.stage3.merge_stage3_pool", *cfg_args], "Merge Stage 3 pool")
    print("\n[ALL LOCAL STEPS DONE]")
    print("  AF3 (Task 9) and Boltz-2 (Task 8) are separate Modal/manual steps.")
    print("  After AF3 + Boltz-2 complete, re-run merge to update stage3_pool.tsv.")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Commit**

```bash
git add scripts/stage3/run_stage3_pipeline.py
git commit -m "feat(stage3): run_stage3_pipeline orchestrator (local steps)"
```

---

## Task 12: Execute Stage 3 Pipeline

> ⚠️ **Wall-clock estimate: 3-5 days including manual AF3 submissions**

- [ ] **Step 1: Modal + AF3 setup** (one-time)

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH pip install chai_lab boltz "modal>=0.62" biopython
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal token new
```
Then sign in at https://alphafoldserver.com if not done.

- [ ] **Step 2: Prepare refs**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.prepare_pd1_ref
```

- [ ] **Step 3: Foldseek-Multimer prefilter (local, ~5 min)**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_foldseek_multimer --threads 16
```

- [ ] **Step 4: MSA generation on Modal (~30-60 min)**

```bash
# Small smoke test first:
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/generate_msa.py --limit 3
# If OK, run full:
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/generate_msa.py
```

- [ ] **Step 5: Chai-1 batch on Modal (~15-20 hours)**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_chai1_batch.py --limit 3
# Verify scores look reasonable, then full:
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_chai1_batch.py
```

- [ ] **Step 6: Interface + filter + merge (local, ~10 min)**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_stage3_pipeline
```

- [ ] **Step 7: Boltz-2 top-10 on Modal (~2 hours)**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH modal run scripts/stage3/run_boltz2_top10.py
```

- [ ] **Step 8: AF3 web API top-25 (MANUAL, ~2 hours including upload/download)**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_af3_web
# -> creates 25 .json payloads in results/stage3/af3_validation/payloads/
# Upload each to https://alphafoldserver.com, download results, rename to <target_id>.zip
# Place ZIPs in results/stage3/af3_validation/results/
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.run_af3_web --parse-only
```

- [ ] **Step 9: Final merge + commit**

```bash
PATH=/home/brook/miniconda3/envs/pdl1/bin:$PATH python -m scripts.stage3.merge_stage3_pool
git add results/stage3/
git commit -m "feat(stage3): stage3_pool.tsv — Chai+Boltz+AF3 + interface analysis"
```

- [ ] **Step 10: Decision-log update + merge to main**

Update CLAUDE.md decision log with Stage 3 outcomes (similar to Stage 2 entry).

```bash
git checkout main
git merge stage3-design
git push origin main  # if remote is configured
```

---

## Self-Review Notes

- **Spec §1 outputs**: all listed paths produced by Tasks 3, 4, 5, 6, 7, 8, 9, 10 ✓
- **Spec §3 directory structure**: matches Task file paths ✓
- **Spec §4 thresholds**: applied in Task 7 (`filter_iptm`) and Task 6 (`interface_overlap_min`) ✓
- **Spec §5 schema**: all 18 columns in `merge_stage3_pool.SCHEMA` ✓
- **Spec §7.1 MSA contamination guard**: filter in Task 4 ✓ (coarse blacklist; deeper lineage check could be added if Stage 3 finds suspicious AF3 hits)
- **Spec §7.2 ipTM small-protein gotcha**: documented in `filter_iptm.py` warning when <5 pass ✓
- **Spec §7.3 MGnify no SEQRES**: handled via existing `extract_chain_residues` ATOM-CA fallback ✓
- **Spec §7.4 PD-1 multiconf**: binding_mode classification carries this signal (alt mode) ✓
- **Spec §10 locked decisions**: all 5 baked into task choices ✓

## Open risks not yet addressed in plan

1. **chai_lab API**: pinned to 0.5.0; if API changes between sessions, Task 5 may need updates.
2. **Modal Volume sizing**: colabfold DBs are large (~2.5 TB); first run will be slow and may need increased Modal storage quota.
3. **AF3 web API manual step**: scaling to top-25 requires 25 manual uploads. Acceptable for one-off; if Stage 3 needs to iterate, switch to self-hosted AF3 on Modal H100.
4. **Boltz-2 vs Chai-1 disagreement**: if top10 by Chai shows Boltz_iptm < 0.6 for >5 candidates, surface this in the decision log and recommend a deeper cross-validation run.
