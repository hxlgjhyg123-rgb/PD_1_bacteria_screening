"""Thin wrapper around Modal Python SDK for Stage 3 batch jobs.

We pin one Modal App ("pdl1-stage3") shared across MSA gen, Chai-1, Boltz-2.
"""
from __future__ import annotations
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
