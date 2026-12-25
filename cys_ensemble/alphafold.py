"""Fetch AlphaFold DB models and read their confidence scores.

Why AlphaFold rather than the PDB, for this project: CysDB covers ~11,600
proteins, most of which have no experimental structure. Restricting the
training set to cysteines that happen to sit in a crystallised protein would
bake the very bias this project sets out to measure -- structural coverage is
itself a proxy for how much a protein has been studied -- straight into the
data. AlphaFold has a model for nearly every protein, so coverage is largely
decoupled from research attention.

This module is deliberately simpler than its sibling ``rcsb``. AlphaFold models
are single-chain (always chain A) and numbered in UniProt coordinates, so the
SIFTS alignment step that ``rcsb`` needs does not exist here: a UniProt residue
number is the author residue number.

Two things still need care:

Isoforms
    AlphaFold DB is keyed on canonical accessions. ``Q8WXH0-2`` has no entry,
    and its residue numbering is its own, so the canonical model is not a
    substitute. ``is_isoform`` flags these; the caller decides.

Absent entries
    Earlier releases split long proteins into overlapping 1,400-residue
    fragments (F1, F2, ...). Release v6 does not: it serves one full-length
    model per protein -- A6H8Y1 arrives whole at 2,624 residues -- and omits
    very long proteins altogether, so titin (Q8WZ42), MACF1 and dystonin
    return 404 for every fragment number. There is therefore nothing to
    reassemble: ask for F1, and treat a 404 as "no model", which is what it is.
"""
from __future__ import annotations

import random
import time
from pathlib import Path

import requests

FILES_URL = "https://alphafold.ebi.ac.uk/files"
DEFAULT_VERSIONS = (6, 4, 5)   # v6 is current; v4 was retired and now 404s

_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": "covalent-ensemble/0.1"})


def is_isoform(accession: str) -> bool:
    """True for a UniProt isoform accession such as ``Q8WXH0-2``.

    AlphaFold DB has no model for these, and because an isoform's residue
    numbering is its own, the canonical model is not a substitute.
    """
    return "-" in accession


def model_url(accession: str, fragment: int = 1, version: int = 6) -> str:
    return f"{FILES_URL}/AF-{accession}-F{fragment}-model_v{version}.cif"


class DownloadFailed(Exception):
    """The server did not say 404, but the file could not be fetched."""


def download_model(accession: str, out_dir: str | Path, fragment: int = 1,
                   versions: tuple[int, ...] = DEFAULT_VERSIONS,
                   retries: int = 6, pause: float = 0.2) -> Path | None:
    """Download one AlphaFold model, cached on disk.

    Returns the path, or None when every version answers 404, which is the
    only evidence that AlphaFold has no model for this accession. Raises
    ``DownloadFailed`` when a request failed for any other reason and did not
    recover, so the caller can tell a missing structure from a missed one.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    for version in versions:
        dest = out_dir / f"AF-{accession}-F{fragment}-model_v{version}.cif"
        if dest.exists() and dest.stat().st_size > 0:
            return dest

    last_error = None
    for version in versions:
        dest = out_dir / f"AF-{accession}-F{fragment}-model_v{version}.cif"
        url = model_url(accession, fragment, version)
        delay = 1.0
        for attempt in range(retries):
            try:
                r = _SESSION.get(url, timeout=120)
            except requests.RequestException as exc:
                last_error = f"{type(exc).__name__}"
            else:
                if r.status_code == 404:
                    break                       # this version has no such file
                if r.ok and r.content:
                    tmp = dest.with_suffix(".cif.part")
                    tmp.write_bytes(r.content)
                    tmp.rename(dest)            # atomic: a killed run leaves no half file
                    time.sleep(pause)
                    return dest
                last_error = f"HTTP {r.status_code}"
            # jitter, so parallel workers do not retry in lockstep
            time.sleep(delay + random.random())
            delay = min(delay * 2, 60)
        else:
            raise DownloadFailed(f"{accession} F{fragment} v{version}: {last_error}")
    if last_error is not None:
        raise DownloadFailed(f"{accession} F{fragment}: {last_error}")
    return None


def plddt(structure, chain_id: str, resseq: int) -> float | None:
    """AlphaFold writes per-residue pLDDT into the B-factor column.

    Useful twice over: as a feature, because low-confidence regions are often
    genuinely disordered, and as a quality filter, because geometry measured in
    a region the model is unsure about is instrument noise.
    """
    model = next(structure.get_models())
    if chain_id not in model:
        return None
    chain = model[chain_id]
    if (" ", resseq, " ") not in chain:
        return None
    residue = chain[(" ", resseq, " ")]
    atom = residue["CA"] if "CA" in residue else next(iter(residue), None)
    if atom is None:
        return None
    return float(atom.get_bfactor())
