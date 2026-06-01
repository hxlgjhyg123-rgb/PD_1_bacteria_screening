"""Build the rescreen manifest: candidate_id, source tag, sequence, local-PDB flag."""
from __future__ import annotations
from pathlib import Path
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

    s2 = pd.read_csv(stage2_strict, sep="\t")
    strict_afdb = set(s2[s2["target_id"].str.startswith("AF-")]["target_id"])
    cv = pd.read_csv(cross_val, sep="\t")
    s1 = pd.read_csv(stage1_pool, sep="\t")

    # control_positive (8): 7 strong binders from cross_val (chai_pass=True) + A0A7W6HUA9
    # Added first so drop_duplicates(keep="first") preserves the control_positive label
    # when a chai_pass candidate also appears in mgnify_unknown.
    pos = cv[cv["chai_pass"] == True]["target_id"].tolist()
    assert len(pos) == 7, f"expected 7 chai_pass candidates, got {len(pos)}"
    for tid in pos:
        pdb_dir = "afdb" if str(tid).startswith("AF-") else "mgnify"
        pdb = structures_root / pdb_dir / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "control_positive",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})
    # +A0A7W6HUA9 (already in afdb_stage2_strict but tagged separately for clarity)
    a7_pdb = structures_root / "afdb" / f"{A0A7W6HUA9_ID}.pdb"
    rows.append({"target_id": A0A7W6HUA9_ID + "_ctrl",
                 "source": "control_positive",
                 "sequence": _extract_seq(a7_pdb), "has_local_pdb": a7_pdb.exists()})

    # control_negative (1): A0A316RCM8 564-650 (sequence supplied, no PDB needed)
    rows.append({"target_id": A0A316RCM8_ID, "source": "control_negative",
                 "sequence": A0A316RCM8_SEQ, "has_local_pdb": False})

    # afdb_stage2_strict (123)
    for tid in sorted(strict_afdb):
        pdb = structures_root / "afdb" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "afdb_stage2_strict",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

    # mgnify_unknown (up to 18; 1 may be pre-empted by control_positive via dedup)
    mgu = cv[cv["origin"] == "mgnify_unknown"]["target_id"].tolist()
    for tid in mgu:
        pdb = structures_root / "mgnify" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "mgnify_unknown",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

    # afdb_stage1_lost (1872): in stage 1 AFDB, NOT in stage2 strict
    s1_afdb = set(s1[s1["target_id"].str.startswith("AF-")]["target_id"])
    lost = sorted(s1_afdb - strict_afdb)
    for tid in lost:
        pdb = structures_root / "afdb" / f"{tid}.pdb"
        rows.append({"target_id": tid, "source": "afdb_stage1_lost",
                     "sequence": _extract_seq(pdb), "has_local_pdb": pdb.exists()})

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
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False)
    print(f"[OK] {len(df)} candidates -> {out}")
    print(df["source"].value_counts())
    missing = df[df["has_local_pdb"] == False]
    print(f"\nMissing local PDB: {len(missing)} candidates (Task 3 will fetch)")


if __name__ == "__main__":
    main()
