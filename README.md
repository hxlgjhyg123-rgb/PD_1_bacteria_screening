# PD-1/PD-L1 Bacterial Mimicry Screening

Computational pipeline to identify gut bacterial proteins that structurally mimic human PD-L1 and may bind PD-1. See `CLAUDE.md` for project background and design decisions.

## Status

- [x] Stage 0: project bootstrap, reference structures, Tier 1 list
- [ ] Stage 1: online prescreen (cluster.foldseek.com + search.foldseek.com)
- [ ] Stage 2: local Foldseek three-strategy intersection + human homology filter
- [ ] Stage 3: complex prediction (Foldseek-Multimer + Boltz-2/Chai-1 + AF3)
- [ ] Stage 4: scoring + diversity-constrained final 10 candidates

## Setup

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Stage 0: bootstrap

```powershell
python data/refs/prep_refs.py
pytest tests/ -v
```

## Stage 1: online prescreen

See [docs/superpowers/specs/2026-05-14-stage0-stage1-bootstrap-design.md](docs/superpowers/specs/2026-05-14-stage0-stage1-bootstrap-design.md) §6 and the execution runbook in [docs/superpowers/plans/2026-05-14-stage0-stage1-bootstrap.md](docs/superpowers/plans/2026-05-14-stage0-stage1-bootstrap.md) Task 12.

## Docs

- Design specs: `docs/superpowers/specs/`
- Implementation plans: `docs/superpowers/plans/`
- Per-decision notes: `docs/decisions/`
