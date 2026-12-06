#!/usr/bin/env python3
"""Step 2 — download each structure and measure the cysteine's environment.

Writes per_structure_measurements.csv: one row per chain from step 1, with the
sulfur's solvent exposure, its aromatic and basic neighbours, and any ligand
sitting in the site.

    python scripts/02_measure_ensemble.py --index structure_index.csv
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cys_ensemble import measure, rcsb

FIELDS = ["gene", "uniprot", "cys_uniprot", "drug", "entry_id",
          "auth_asym_id", "auth_resseq", "status", "resname", "sg_sasa_complex",
          "sg_sasa_chain", "sg_rel_exposure", "sg_rel_exposure_chain",
          "n_aromatic_6A", "n_basic_8A", "n_heavy_atoms_8A",
          "n_aromatic_6A_chain", "n_basic_8A_chain", "n_heavy_atoms_8A_chain",
          "n_chains_in_8A_shell", "ligand_within_5A", "ligand_min_dist"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--index", default="structure_index.csv")
    ap.add_argument("--out", default="per_structure_measurements.csv")
    ap.add_argument("--structures", default="structures")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.index)))
    by_entry = defaultdict(list)
    for r in rows:
        by_entry[r["entry_id"]].append(r)

    out_rows, failures = [], 0
    for n, (entry_id, chains) in enumerate(sorted(by_entry.items()), 1):
        path = rcsb.download_structure(entry_id, args.structures, fmt="cif")
        if path is None:
            print(f"[{n}/{len(by_entry)}] {entry_id}: download failed")
            failures += 1
            continue
        try:
            structure = measure.load_structure(path)
        except Exception as exc:
            print(f"[{n}/{len(by_entry)}] {entry_id}: parse failed ({type(exc).__name__})")
            failures += 1
            continue

        # one cache per entry: the whole-complex SASA is the same for all its
        # chains, so this collapses N freesasa runs into one
        sasa_cache: dict = {}
        for r in chains:
            result = measure.measure_site(structure, r["auth_asym_id"], int(r["auth_resseq"]),
                                          sasa_cache=sasa_cache)
            if result is None:
                result = {"status": "chain_absent"}
            out_rows.append({**{k: r.get(k) for k in FIELDS if k in r}, **result})
        print(f"[{n}/{len(by_entry)}] {entry_id}: {len(chains)} chains measured")

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out_rows)
    ok = sum(1 for r in out_rows if r.get("status") == "ok")
    print(f"\nwrote {args.out}: {ok}/{len(out_rows)} chains measured cleanly, {failures} entries skipped")


if __name__ == "__main__":
    main()
