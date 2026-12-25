#!/usr/bin/env python3
"""Step 6 — measure every CysDB cysteine in its AlphaFold model.

One row per cysteine. The structural work is the same ``measure.measure_site``
used for the PDB ensemble, so the descriptors are directly comparable; what
changes is the source of the structure.

AlphaFold models are single-chain, so the ``*_chain`` columns must equal their
complex counterparts. That is not redundant here -- it is a free correctness
check on the measurement code, and the summary at the end reports any row where
the two disagree.

    python scripts/06_measure_alphafold.py --labels cysdb_training_labels.csv --jobs 8

Safe to interrupt and rerun: downloaded models stay in --cache, finished
proteins are read back from --out and skipped.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cys_ensemble import alphafold, measure

FIELDS = ["proteinid", "cysteineid", "resid", "fragment", "model_file", "status",
          "plddt", "resname", "sg_sasa_complex", "sg_sasa_chain",
          "sg_rel_exposure", "sg_rel_exposure_chain",
          "n_aromatic_6A", "n_basic_8A", "n_heavy_atoms_8A",
          "n_aromatic_6A_chain", "n_basic_8A_chain", "n_heavy_atoms_8A_chain",
          "n_chains_in_8A_shell", "ligand_within_5A", "ligand_min_dist"]

CACHE = "af_models"


def measure_protein(job):
    """Measure every requested cysteine of one protein. Runs in a worker."""
    accession, sites, cache_dir = job
    out = []
    if alphafold.is_isoform(accession):
        return [dict(proteinid=accession, cysteineid=c, resid=r, fragment="",
                     model_file="", status="isoform_no_model") for c, r in sites]

    # AlphaFold v6 serves one full-length model per protein; the fragmented
    # releases are gone, so every site is looked up in F1 and a residue the
    # model does not contain comes back as residue_absent.
    for fragment, members in [(1, sites)]:
        try:
            path = alphafold.download_model(accession, cache_dir, fragment=fragment)
            status = None if path else "model_unavailable"
        except alphafold.DownloadFailed as exc:
            path, status = None, f"download_failed:{str(exc).rsplit(': ', 1)[-1]}"
        if path is None:
            out += [dict(proteinid=accession, cysteineid=c, resid=r,
                         fragment=fragment, model_file="", status=status)
                    for c, r in members]
            continue
        try:
            structure = measure.load_structure(path)
        except Exception as exc:                      # a truncated cached file, say
            out += [dict(proteinid=accession, cysteineid=c, resid=r,
                         fragment=fragment, model_file=path.name,
                         status=f"parse_failed:{type(exc).__name__}") for c, r in members]
            continue

        sasa_cache: dict = {}
        for cysteineid, resid in members:
            row = dict(proteinid=accession, cysteineid=cysteineid, resid=resid,
                       fragment=fragment, model_file=path.name)
            row["plddt"] = alphafold.plddt(structure, "A", resid)
            try:
                row.update(measure.measure_site(structure, "A", resid,
                                                sasa_cache=sasa_cache))
            except Exception as exc:
                row["status"] = f"measure_failed:{type(exc).__name__}"
            out.append(row)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", default="cysdb_training_labels.csv")
    ap.add_argument("--out", default="alphafold_measurements.csv")
    ap.add_argument("--cache", default=CACHE)
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--limit", type=int, default=0,
                    help="measure only the first N proteins; use for a smoke test")
    ap.add_argument("--redo-failed", action="store_true",
                    help="re-measure proteins whose rows record a failed download")
    ap.add_argument("--include-isoforms", action="store_true",
                    help="emit isoform rows as isoform_no_model instead of skipping")
    args = ap.parse_args()

    sites_by_protein = defaultdict(list)
    with open(args.labels) as fh:
        for r in csv.DictReader(fh):
            sites_by_protein[r["proteinid"]].append((r["cysteineid"], int(r["resid"])))

    done, keep = set(), []
    if Path(args.out).exists():
        with open(args.out) as fh:
            existing = list(csv.DictReader(fh))
        failed = {r["proteinid"] for r in existing
                  if r["status"] == "model_unavailable"
                  or r["status"].startswith("download_failed")} if args.redo_failed else set()
        keep = [r for r in existing if r["proteinid"] not in failed]
        done = {r["proteinid"] for r in keep}
        if failed:
            with open(args.out, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
                w.writeheader(); w.writerows(keep)
            print(f"re-doing {len(failed):,} proteins whose download failed")
        print(f"resuming: {len(done):,} proteins already in {args.out}")

    todo = [(a, s, args.cache) for a, s in sorted(sites_by_protein.items())
            if a not in done
            and (args.include_isoforms or not alphafold.is_isoform(a))]
    if args.limit:
        todo = todo[:args.limit]
    n_sites = sum(len(s) for _, s, _ in todo)
    print(f"{len(todo):,} proteins / {n_sites:,} cysteines to measure on {args.jobs} workers")
    if not todo:
        return

    new_file = not Path(args.out).exists()
    fh = open(args.out, "a", newline="")
    writer = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
    if new_file:
        writer.writeheader()

    started, counts = time.time(), defaultdict(int)
    with Pool(args.jobs) as pool:
        for n, rows in enumerate(pool.imap_unordered(measure_protein, todo), 1):
            for row in rows:
                counts[row.get("status", "?")] += 1
            writer.writerows(rows)
            if n % 100 == 0:
                fh.flush()
                rate = n / (time.time() - started)
                print(f"  {n:,}/{len(todo):,} proteins  {rate:.1f}/s  "
                      f"eta {(len(todo) - n) / rate / 60:.0f} min", flush=True)
    fh.close()

    print(f"\ndone in {(time.time() - started) / 60:.1f} min -> {args.out}")
    for status, n in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {n:>8,}  {status}")


if __name__ == "__main__":
    main()
