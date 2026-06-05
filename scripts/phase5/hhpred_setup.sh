#!/bin/bash
# Track C — HHpred profile-search setup script.
#
# Two paths: LOCAL (download UniRef30, build profiles, query) or REMOTE
# (submit each Tier S sequence to the Tuebingen HHpred web server).
# LOCAL is much faster per-query but requires ~50 GB disk + 10-20 GB RAM.

set -euo pipefail

DB_DIR="data/dbs/hhsuite"
mkdir -p "$DB_DIR"

# ---------- LOCAL ----------
# UniRef30 2023_02 (recommended for distant homolog detection)
URL_UR30="https://wwwuser.gwdguser.de/~compbiol/data/hhsuite/databases/hhsuite_dbs/UniRef30_2023_02_hhsuite.tar.gz"
# pdb70 (smaller, structural homology only)
URL_PDB70="https://wwwuser.gwdguser.de/~compbiol/data/hhsuite/databases/hhsuite_dbs/pdb70_from_mmcif_latest.tar.gz"

echo "==================================="
echo "HHsuite database download options"
echo "==================================="
echo ""
echo "[A] UniRef30 2023_02 (~50 GB, ~20 GB after decompression)"
echo "    Best for: finding distant bacterial homologs of Tier S candidates"
echo "    Command:"
echo "        cd $DB_DIR"
echo "        aria2c -x16 -s16 -c $URL_UR30"
echo "        tar xzf UniRef30_2023_02_hhsuite.tar.gz"
echo ""
echo "[B] pdb70 (~12 GB)"
echo "    Best for: finding PDB structural homologs (no functional inference)"
echo "    Command:"
echo "        cd $DB_DIR"
echo "        aria2c -x16 -s16 -c $URL_PDB70"
echo "        tar xzf pdb70_from_mmcif_latest.tar.gz"
echo ""
echo "[C] REMOTE — Tuebingen HHpred web server (no local DB needed)"
echo "    Best for: ad-hoc queries; slower per-query (~10 min wait)"
echo "    Use: scripts/phase5/hhpred_remote.py"
echo ""
echo "Recommended workflow (most pragmatic):"
echo "  1. Use REMOTE (C) for the 4 Tier S sequences NOW for proof-of-concept"
echo "  2. Download UniRef30 (A) overnight if remote results look productive"
echo "  3. Re-run profile search locally on full Phase-5 expanded pool"
