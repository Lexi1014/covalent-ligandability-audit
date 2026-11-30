"""Talk to RCSB: find every PDB structure of a UniProt target, and map a
UniProt residue number onto the author numbering used in each structure.

The UniProt -> author-numbering step is the part people usually get wrong.
Crystal structures are numbered however the depositor chose: constructs start
at residue 1, loops go missing, tags shift everything. If you assume
"UniProt 488 == residue 488 in the file" you will silently measure the wrong
atom in a sizeable fraction of entries. We use RCSB's own SIFTS-derived
alignment instead.
"""
from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Iterable

import requests

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_URL = "https://data.rcsb.org/rest/v1/core"
FILES_URL = "https://files.rcsb.org/download"

_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": "covalent-ensemble/0.1"})


class Cache:
    """Tiny on-disk JSON cache so reruns don't re-hammer the API."""

    def __init__(self, root: str | Path = "cache"):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def path(self, key: str) -> Path:
        return self.root / f"{key.replace('/', '_')}.json"

    def get(self, key: str):
        p = self.path(key)
        if p.exists():
            return json.loads(p.read_text())
        return None

    def put(self, key: str, value) -> None:
        self.path(key).write_text(json.dumps(value))


def _get_json(url: str, cache: Cache | None, key: str, pause: float = 0.1):
    if cache is not None:
        hit = cache.get(key)
        if hit is not None:
            return hit
    r = _SESSION.get(url, timeout=30)
    if r.status_code == 404:
        data = None
    else:
        r.raise_for_status()
        data = r.json()
    if cache is not None:
        cache.put(key, data)
    time.sleep(pause)
    return data


def entities_for_uniprot(accession: str, cache: Cache | None = None) -> list[str]:
    """Every polymer entity ("5P9I_1") in the PDB mapped to this UniProt accession."""
    key = f"search_{accession}"
    if cache is not None:
        hit = cache.get(key)
        if hit is not None:
            return hit
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers"
                        ".reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": accession,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers"
                        ".reference_sequence_identifiers.database_name",
                        "operator": "exact_match",
                        "value": "UniProt",
                    },
                },
            ],
        },
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": 5000},
            "results_verbosity": "compact",
        },
    }
    r = _SESSION.post(SEARCH_URL, json=query, timeout=60)
    if r.status_code == 204:          # RCSB returns 204 for "no hits"
        out: list[str] = []
    else:
        r.raise_for_status()
        out = r.json().get("result_set", [])
    if cache is not None:
        cache.put(key, out)
    return out


def entity_alignment(entry_id: str, entity_id: str, accession: str,
                     cache: Cache | None = None) -> list[dict]:
    """SIFTS aligned regions tying this entity's sequence to the UniProt sequence."""
    url = f"{DATA_URL}/polymer_entity/{entry_id}/{entity_id}"
    data = _get_json(url, cache, f"entity_{entry_id}_{entity_id}")
    if not data:
        return []
    regions: list[dict] = []
    for align in data.get("rcsb_polymer_entity_align", []) or []:
        if align.get("reference_database_accession") != accession:
            continue
        regions.extend(align.get("aligned_regions", []) or [])
    return regions


def entity_asym_ids(entry_id: str, entity_id: str, cache: Cache | None = None) -> list[str]:
    url = f"{DATA_URL}/polymer_entity/{entry_id}/{entity_id}"
    data = _get_json(url, cache, f"entity_{entry_id}_{entity_id}")
    if not data:
        return []
    ids = data.get("rcsb_polymer_entity_container_identifiers", {})
    return ids.get("asym_ids", []) or []


def uniprot_to_entity_seq_id(regions: Iterable[dict], uniprot_pos: int) -> int | None:
    """Translate a UniProt residue number into this entity's sequence index."""
    for reg in regions:
        ref_beg = reg.get("ref_beg_seq_id")
        ent_beg = reg.get("entity_beg_seq_id")
        length = reg.get("length")
        if None in (ref_beg, ent_beg, length):
            continue
        if ref_beg <= uniprot_pos < ref_beg + length:
            return ent_beg + (uniprot_pos - ref_beg)
    return None


def instance_auth_mapping(entry_id: str, asym_id: str, cache: Cache | None = None):
    """Return (auth_asym_id, [auth residue number per entity seq index])."""
    url = f"{DATA_URL}/polymer_entity_instance/{entry_id}/{asym_id}"
    data = _get_json(url, cache, f"inst_{entry_id}_{asym_id}")
    if not data:
        return None, []
    ids = data.get("rcsb_polymer_entity_instance_container_identifiers", {})
    return ids.get("auth_asym_id"), ids.get("auth_to_entity_poly_seq_mapping", []) or []


def entity_seq_id_to_auth(mapping: list, entity_seq_id: int) -> int | None:
    """auth_to_entity_poly_seq_mapping is 1-indexed by entity sequence position."""
    idx = entity_seq_id - 1
    if idx < 0 or idx >= len(mapping):
        return None
    value = mapping[idx]
    try:
        return int(value)
    except (TypeError, ValueError):
        return None          # insertion codes etc. — skip rather than guess


def download_structure(entry_id: str, out_dir: str | Path, fmt: str = "cif") -> Path | None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"{entry_id.lower()}.{fmt}"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    url = f"{FILES_URL}/{entry_id.upper()}.{fmt}"
    try:
        r = _SESSION.get(url, timeout=120)
        r.raise_for_status()
    except requests.RequestException:
        return None
    dest.write_bytes(r.content)
    return dest
