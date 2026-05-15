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
UNIPROT_TAXONOMY_URL = "https://rest.uniprot.org/taxonomy/search"

AFDB_ID_RX = re.compile(r"^AF-([A-Z0-9]+)(?:-\d+)?-F\d+")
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


def _get_with_retry(url: str, timeout: int = 30, retries: int = 5) -> requests.Response:
    """GET with retry on transient network failures (timeout, connection reset)."""
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            return requests.get(url, timeout=timeout)
        except (requests.exceptions.ConnectionError, requests.exceptions.Timeout) as e:
            last_exc = e
            time.sleep(min(2 ** attempt, 30))
    raise last_exc  # type: ignore[misc]


def fetch_uniprot_lineage(accession: str, cache_file: Path) -> dict:
    cache = _load_cache(cache_file)
    if accession in cache:
        return cache[accession]
    r = _get_with_retry(UNIPROT_URL.format(acc=accession), timeout=30)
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


def kingdom_from_lineage(lineage: list[dict]) -> str:
    """Return 'bacteria', 'archaea', 'eukaryota', 'viruses', or 'unknown' based
    on the domain marker in the UniProt lineage."""
    names = {t.get("scientificName") or "" for t in lineage}
    if "Bacteria" in names:
        return "bacteria"
    if "Archaea" in names:
        return "archaea"
    if "Eukaryota" in names:
        return "eukaryota"
    if "Viruses" in names:
        return "viruses"
    return "unknown"


def fetch_taxonomy_by_name(organism_name: str, cache_file: Path) -> dict:
    """Look up a taxonomy entry by scientific name (used when the UniProt entry
    is deprecated/inactive). Cache is the same JSON keyed by `_byname::<name>`."""
    if not organism_name:
        return {"lineage": [], "missing": True}
    cache = _load_cache(cache_file)
    cache_key = f"_byname::{organism_name}"
    if cache_key in cache:
        return cache[cache_key]
    last_exc: Exception | None = None
    for attempt in range(5):
        try:
            params = {"query": organism_name, "format": "json", "size": 1, "fields": "lineage"}
            r = requests.get(UNIPROT_TAXONOMY_URL, params=params, timeout=30)
            break
        except (requests.exceptions.ConnectionError, requests.exceptions.Timeout) as e:
            last_exc = e
            time.sleep(min(2 ** attempt, 30))
    else:
        raise last_exc  # type: ignore[misc]
    if r.status_code != 200:
        cache[cache_key] = {"lineage": [], "missing": True}
        _save_cache(cache_file, cache)
        return cache[cache_key]
    data = r.json()
    results = data.get("results") or []
    if not results:
        cache[cache_key] = {"lineage": [], "missing": True}
        _save_cache(cache_file, cache)
        time.sleep(0.2)
        return cache[cache_key]
    # UniProt taxonomy "lineage" is a list of taxon objects with scientificName/rank
    raw = results[0].get("lineage") or []
    norm = []
    for entry in raw:
        if isinstance(entry, str):
            norm.append({"scientificName": entry, "taxonId": None})
        else:
            norm.append({
                "scientificName": entry.get("scientificName"),
                "taxonId": entry.get("taxonId"),
            })
    result = {"lineage": norm}
    cache[cache_key] = result
    _save_cache(cache_file, cache)
    time.sleep(0.2)
    return result


def enrich_organism_phylum(
    target_ids: list[str],
    cache_file: Path,
    fallback_organism_names: dict[str, str] | None = None,
) -> dict[str, dict]:
    """Returns {target_id: {"organism", "phylum", "kingdom", "accession"}}.

    Targets without a resolvable UniProt accession (e.g. MGnify IDs) get
    `accession=None` and `kingdom='unknown'`; their organism/kingdom must be
    resolved by Stage 2's local pipeline against UHGG/MGnify metadata.

    If `fallback_organism_names` is provided and a target's UniProt lookup
    returned empty lineage (e.g. inactive/deprecated entry), the function
    falls back to UniProt's taxonomy search by organism scientific name.
    This rescues kingdom classification for deprecated UniProt accessions
    that AFDB still has structures for.
    """
    fallback_organism_names = fallback_organism_names or {}
    out: dict[str, dict] = {}
    for tid in target_ids:
        acc = accession_from_afdb_id(tid)
        if acc is None:
            out[tid] = {"organism": None, "phylum": None, "kingdom": "unknown", "accession": None}
            continue
        info = fetch_uniprot_lineage(acc, cache_file)
        lineage = info.get("lineage", [])
        organism = info.get("organism")
        if not lineage and tid in fallback_organism_names:
            name = fallback_organism_names[tid]
            tax_info = fetch_taxonomy_by_name(name, cache_file)
            lineage = tax_info.get("lineage", [])
            if not organism:
                organism = name
        out[tid] = {
            "organism": organism,
            "phylum": phylum_from_lineage(lineage),
            "kingdom": kingdom_from_lineage(lineage),
            "accession": acc,
        }
    return out
