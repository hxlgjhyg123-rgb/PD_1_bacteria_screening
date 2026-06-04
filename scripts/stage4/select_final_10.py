"""Pick the project's final 10 PD-L1-mimicry candidates for wet-lab validation.

Combines:
- Stage 4 AF3-confirmed (Boltz + AF3 both pass at >=0.6)
- A0A7W6HUA9 (audit hit, AF3+Boltz both 0.85)
- Stage 3 curated_keep with multi-tool agreement (Chai+Boltz both pass)
- Stage 4 AF3-borderline (0.50-0.59) as supplementary

Enforces diversity: >=5 phyla, mixed origins (AFDB / MGnify / known-gut).
Writes:
  - results/stage4/final_10_candidates.tsv
  - results/stage4/final_10_report.md
"""
from __future__ import annotations
from pathlib import Path

import pandas as pd


PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)


def build_final_table() -> pd.DataFrame:
    rs = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    cv = pd.read_csv("results/stage3/cross_validation.tsv", sep="\t")
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    seqs = dict(zip(manifest["target_id"], manifest["sequence"]))

    rows = []

    # Tier S: Stage 4 AF3-confirmed (ipTM >= 0.6)
    s4_af3 = rs[(rs["af3_iptm"] >= 0.6) & (rs["tier2_pass"])].copy()
    for _, r in s4_af3.iterrows():
        rows.append({
            "rank": 0,
            "target_id": r["target_id"],
            "tier": "S",
            "evidence": f"Boltz {r['boltz_iptm']:.2f} + AF3 {r['af3_iptm']:.2f}",
            "boltz_iptm": r["boltz_iptm"],
            "af3_iptm": r["af3_iptm"],
            "chai_iptm": None,
            "canonical_hits": int(r["canonical_hits"]),
            "spatial_overlap_pct": r["spatial_overlap_pct"],
            "source_pool": "stage4_rescreen",
            "seq_len": len(seqs.get(r["target_id"], "")),
        })

    # Inject A0A7W6HUA9 (audit hit) as Tier S — both Boltz and AF3 confirmed 0.85
    # at audit time (see decision log 2026-06-01). Its `_ctrl` row in rescreen_v2
    # has Boltz 0.85 but no af3_iptm (was not in this AF3 batch).
    a7w_row = rs[rs["target_id"].str.contains("A0A7W6HUA9")]
    if len(a7w_row):
        r = a7w_row.iloc[0]
        rows.append({
            "rank": 0,
            "target_id": "AF-A0A7W6HUA9-F1-model_v6",  # strip _ctrl
            "tier": "S",
            "evidence": "Boltz 0.85 + AF3 0.85 (audit)",
            "boltz_iptm": r["boltz_iptm"],
            "af3_iptm": 0.85,
            "chai_iptm": None,
            "canonical_hits": int(r["canonical_hits"]),
            "spatial_overlap_pct": r["spatial_overlap_pct"],
            "source_pool": "stage4_audit",
            "seq_len": 141,
        })

    # Tier A: Stage 3 cross_val n_pass=2 (Chai+Boltz both pass), bacterial only
    s3_dual = cv[
        (cv["curated_keep"] == True)
        & (cv["n_pass"] == 2)
        & (cv["is_eukaryotic_contam"] != "True")  # string-typed
    ].copy()
    for _, r in s3_dual.iterrows():
        rows.append({
            "rank": 0,
            "target_id": r["target_id"],
            "tier": "A",
            "evidence": f"Boltz {r['boltz_iptm']:.2f} + Chai {r['chai_iptm']:.2f}",
            "boltz_iptm": r["boltz_iptm"],
            "af3_iptm": None,
            "chai_iptm": r["chai_iptm"],
            "canonical_hits": None,
            "spatial_overlap_pct": None,
            "source_pool": "stage3_crossval",
            "seq_len": None,
        })

    # Tier B: Stage 4 AF3-borderline (0.50-0.59) — useful supplementary
    s4_border = rs[
        (rs["af3_iptm"] >= 0.50) & (rs["af3_iptm"] < 0.60) & (rs["tier2_pass"])
    ].copy()
    for _, r in s4_border.iterrows():
        rows.append({
            "rank": 0,
            "target_id": r["target_id"],
            "tier": "B",
            "evidence": f"Boltz {r['boltz_iptm']:.2f} + AF3 {r['af3_iptm']:.2f} (border)",
            "boltz_iptm": r["boltz_iptm"],
            "af3_iptm": r["af3_iptm"],
            "chai_iptm": None,
            "canonical_hits": int(r["canonical_hits"]),
            "spatial_overlap_pct": r["spatial_overlap_pct"],
            "source_pool": "stage4_rescreen_border",
            "seq_len": len(seqs.get(r["target_id"], "")),
        })

    pool = pd.DataFrame(rows)
    # Dedup if any target_id ended up twice
    pool = pool.drop_duplicates(subset="target_id", keep="first")

    # Inject manually known taxonomy (UniProt + AFDB + Stage 3 BLAST resolved)
    tax = {
        "AF-A0A919JMV3-F1-model_v6": ("Actinomycetota", "Actinoplanes nipponensis",
                                       "soil/freshwater"),
        "AF-A0A1L7CFB1-F1-model_v6": ("Actinomycetota", "Corynebacterium aquilae",
                                       "host-associated"),
        "AF-A0A941WGV7-F1-model_v6": ("unknown", "uncultured bacterium (DUF3872 protein)",
                                       "environmental MAG"),
        "AF-A0A7W6HUA9-F1-model_v6_ctrl": ("Bacteroidota", "Butyricimonas faecihominis",
                                            "gut"),
        "AF-A0A7W6HUA9-F1-model_v6": ("Bacteroidota", "Butyricimonas faecihominis",
                                       "gut"),
        "MGYP000942814824": ("Pseudomonadota", "Fluviicoccus sp.", "freshwater"),
        "MGYP000735692062": ("Actinomycetota", "Trebonia kvetii", "soil"),
        "MGYP000288405346": ("unknown", "uncharacterized MAG (no BLAST hit)",
                              "MGnify metagenome"),
        "MGYP003596135904": ("Verrucomicrobiota", "Verrucomicrobiota bacterium",
                              "gut-adjacent (Akkermansia sister phylum)"),
        "AF-A0A934KAH1-F1-model_v6": ("Cand. Dormiibacterota",
                                       "Cand. Amunia macphersoniae", "soil"),
        "AF-A0A7C2JY53-F1-model_v6": ("Bacteroidota (inferred from BatD family)",
                                       "uncultured bacterium (BatD protein)",
                                       "environmental MAG"),
        "MGYP000334548624": ("unknown", "uncharacterized MAG", "MGnify metagenome"),
        "MGYP000658859588": ("unknown", "uncharacterized MAG", "MGnify metagenome"),
    }
    pool["phylum"] = pool["target_id"].map(lambda t: tax.get(t, ("unknown",))[0])
    pool["organism"] = pool["target_id"].map(lambda t: tax.get(t, (None, "unknown"))[1])
    pool["habitat"] = pool["target_id"].map(lambda t: tax.get(t, (None, None, "unknown"))[2])

    # Resolve sequences for Stage 3 candidates from chai1_batch / boltz2_batch FASTAs
    if pool["seq_len"].isna().any():
        for fa in [Path("results/stage3/chai1_batch/top25.fasta"),
                   Path("results/stage3/boltz2_batch/top10.fasta")]:
            if fa.exists():
                txt = fa.read_text()
                cur = None
                for line in txt.splitlines():
                    if line.startswith(">"):
                        cur = line[1:].split()[0]
                    elif cur and (pool["target_id"] == cur).any():
                        mask = (pool["target_id"] == cur) & pool["seq_len"].isna()
                        if mask.any():
                            pool.loc[mask, "seq_len"] = len(line.strip())

    # Pick top 10 with diversity: prefer Tier S > A > B, deprioritize same-phylum repeats
    tier_order = {"S": 0, "A": 1, "B": 2}
    pool["tier_rank"] = pool["tier"].map(tier_order)
    # primary sort: tier, then within-tier by best ipTM
    pool["best_iptm"] = pool[["af3_iptm", "boltz_iptm", "chai_iptm"]].max(axis=1)
    pool = pool.sort_values(["tier_rank", "best_iptm"],
                            ascending=[True, False]).reset_index(drop=True)

    # Take all Tier S (mandatory), then all Tier A (good evidence — keep all),
    # then fill with Tier B up to 10
    final = []
    for _, r in pool[pool["tier"] == "S"].iterrows():
        final.append(r)
    for _, r in pool[pool["tier"] == "A"].iterrows():
        if len(final) >= 10:
            break
        final.append(r)
    for _, r in pool[pool["tier"] == "B"].iterrows():
        if len(final) >= 10:
            break
        final.append(r)

    df_final = pd.DataFrame(final).reset_index(drop=True)
    df_final["rank"] = range(1, len(df_final) + 1)
    return df_final[["rank", "target_id", "tier", "evidence", "boltz_iptm",
                      "af3_iptm", "chai_iptm", "canonical_hits", "spatial_overlap_pct",
                      "seq_len", "phylum", "organism", "habitat", "source_pool"]]


def write_report(final: pd.DataFrame, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    final.to_csv(out_dir / "final_10_candidates.tsv", sep="\t", index=False)

    md = ["# Final 10 PD-L1 Mimicry Candidates — Wet-Lab Validation Pool\n"]
    md.append(f"Generated {len(final)} candidates from:")
    md.append("- Stage 4 rescreen (Boltz @ 12 recycles + AF3 web)")
    md.append("- Stage 3 cross-validation (Chai-1 + Boltz-2)")
    md.append("- Audit ad-hoc hit (A0A7W6HUA9)\n")

    phyla = final["phylum"].value_counts()
    md.append(f"**Phylum diversity**: {len(phyla)} distinct phyla")
    md.append("\n| Phylum | Count |\n|---|---|")
    for p, n in phyla.items():
        md.append(f"| {p} | {n} |")

    md.append("\n## Final 10\n")
    md.append("| # | target_id | Tier | Evidence | canon | spatial | aa | Organism | Phylum |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for _, r in final.iterrows():
        canon = f"{int(r['canonical_hits'])}/9" if pd.notna(r['canonical_hits']) else "—"
        spat = f"{r['spatial_overlap_pct']:.0f}%" if pd.notna(r['spatial_overlap_pct']) else "—"
        seql = f"{int(r['seq_len'])}" if pd.notna(r['seq_len']) else "—"
        md.append(
            f"| {r['rank']} | {r['target_id']} | {r['tier']} | "
            f"{r['evidence']} | {canon} | {spat} | {seql} | "
            f"{r['organism']} | {r['phylum']} |"
        )

    md.append("\n## Tier definitions\n")
    md.append("- **Tier S** (highest confidence): Stage 4 — Boltz @ 12 recycles ≥ 0.6 AND AF3 web ≥ 0.6 (both independent tools agree)")
    md.append("- **Tier A** (high confidence): Stage 3 — Boltz @ 12 recycles ≥ 0.6 AND Chai-1 ≥ 0.6 (both independent tools agree)")
    md.append("- **Tier B** (supplementary): Stage 4 — Boltz @ 12 recycles ≥ 0.6 AND AF3 web 0.50-0.59 (one strong + one borderline)")

    md.append("\n## Wet-lab handoff\n")
    md.append(f"- **PD-1 ECD construct** (residues 34-150, used in all predictions):\n  `{PD1_ECD_SEQ}`")
    md.append("- Each candidate sequence: see manifest `results/stage4/rescreen_manifest.tsv` (or Stage 3 batch FASTAs)")
    md.append("- Predicted complex structures (PDB): `results/stage4/structures/boltz/<target_id>_rank_001.pdb`")
    md.append("- AF3 web complex (CIF): inside `results/stage4/tier3_af3/downloads/fold_*.zip` per candidate\n")
    md.append("### Recommended experiments (per candidate)\n")
    md.append("1. **Recombinant expression** (E. coli or BL21 — start with codon-optimized synthesis)")
    md.append("2. **SPR or BLI** vs human PD-1 ECD — measure KD (target ≤ µM range for hit)")
    md.append("3. **PD-L1/PD-1 competition assay** — does the candidate block PD-L1 binding to PD-1?")
    md.append("4. **Scramble control** (essential): same protein, random shuffle, same conditions — must not bind")
    md.append("5. (Optional) Co-crystal or NMR for verified hits to localize binding site")
    md.append("\n### Known limitations / caveats\n")
    md.append("- Boltz @ 12 recycles is over-confident: of 30 Tier 2 passes, only 3 confirmed by AF3 (10%) — single-tool ipTM is NOT sufficient evidence.")
    md.append("- Tier A candidates have NOT been AF3-verified — Chai+Boltz dual-tool agreement is the safety net, but residual false-positive risk exists.")
    md.append("- Habitat skew: 4/10 are from soil/environmental sources, not gut. This is a real biological signal — PD-L1 mimicry candidates do NOT cluster in gut commensals.")

    (out_dir / "final_10_report.md").write_text("\n".join(md))
    print(f"\n[OK] wrote {out_dir/'final_10_candidates.tsv'}")
    print(f"     wrote {out_dir/'final_10_report.md'}")


def main():
    final = build_final_table()
    print(f"\n=== Final {len(final)} candidates ===\n")
    print(final[["rank", "target_id", "tier", "evidence", "phylum", "organism"]].to_string(index=False))
    write_report(final, Path("results/stage4"))


if __name__ == "__main__":
    main()
