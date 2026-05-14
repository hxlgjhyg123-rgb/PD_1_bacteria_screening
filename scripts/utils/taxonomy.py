"""UniProt taxonomy lookup with local JSON caching.

Public API:
  - accession_from_afdb_id(target_id): "AF-Q9NZQ7-F1" -> "Q9NZQ7"
  - fetch_uniprot_lineage(accession, cache_file): single-accession lookup
  - phylum_from_lineage(lineage): infer phylum from lineage list
  - enrich_organism_phylum(target_ids, cache_file): batch-enrich

Cache schema:
  {accession: {"organism": str, "lineage": [{"scientificName": str, "taxonId": int}, ...]}}

Phylum heuristic note:
  NCBI Taxonomy in 2023+ introduced clade-level taxa between domain (Bacteria/
  Archaea) and phylum, e.g. "Pseudomonadati" sits between Bacteria and
  Verrucomicrobiota. The "-ati" suffix marks these clades. Phylum names use
  the "-ota" suffix in standardized nomenclature. We skip "-ati" entries and
  return the first "-ota" entry after the domain marker.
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
    lineage_raw = org.get("lineage") or []
    # Some UniProt responses return lineage as a list of strings, others as
    # objects with scientificName/taxonId. Normalize to the object form.
    lineage_norm = []
    for entry in lineage_raw:
        if isinstance(entry, str):
            lineage_norm.append({"scientificName": entry, "taxonId": None})
        else:
            lineage_norm.append({
                "scientificName": entry.get("scientificName"),
                "taxonId": entry.get("taxonId"),
            })
    result = {
        "organism": org.get("scientificName"),
        "lineage": lineage_norm,
    }
    cache[accession] = result
    _save_cache(cache_file, cache)
    time.sleep(0.2)  # be polite to UniProt
    return result


def phylum_from_lineage(lineage: list[dict]) -> str | None:
    """Find phylum name from UniProt lineage. Handles NCBI's post-2023
    intermediate clade level (e.g. "Pseudomonadati") between domain and phylum."""
    names = [t.get("scientificName") or "" for t in lineage]
    saw_domain = False
    for name in names:
        if name in ("Bacteria", "Archaea"):
            saw_domain = True
            continue
        if not saw_domain:
            continue
        # Skip clade-level taxa (suffix "-ati", e.g. Pseudomonadati, Bacillati)
        if name.endswith("ati"):
            continue
        # First non-clade entry after Bacteria/Archaea is the phylum
        return name
    return None


def enrich_organism_phylum(target_ids: list[str], cache_file: Path) -> dict[str, dict]:
    """Returns {target_id: {"organism": str|None, "phylum": str|None, "accession": str|None}}.

    Targets without a resolvable UniProt accession (e.g. MGnify IDs) get
    `accession=None`; their organism/phylum must be resolved by Stage 2's
    local pipeline.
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
            "phylum": phylum_from_lineage(info.get("lineage", [])),
            "accession": acc,
        }
    return out
