#!/usr/bin/env python3
"""Step 1 — find every PDB structure of each target and locate the cysteine in it.

Writes structure_index.csv: one row per (PDB entry, chain) in which the target
cysteine position exists, with the author residue number to measure.

    python scripts/01_find_structures.py --targets targets.csv --out structure_index.csv
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cys_ensemble import rcsb


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default="targets.csv")
    ap.add_argument("--out", default="structure_index.csv")
    ap.add_argument("--cache", default="cache")
    ap.add_argument("--limit", type=int, default=0, help="cap entries per target (for a quick trial run)")
    args = ap.parse_args()

    cache = rcsb.Cache(args.cache)
    targets = list(csv.DictReader(open(args.targets)))
    rows = []

    for t in targets:
        gene, acc = t["gene"], t["uniprot"]
        pos = int(t["cys_uniprot"])
        entities = rcsb.entities_for_uniprot(acc, cache)
        n_total = len(entities)
        if args.limit:
            entities = entities[: args.limit]
        sampled = f" (sampling {len(entities)})" if args.limit else ""
        print(f"{gene} {acc} Cys{pos}: {n_total} polymer entities in the PDB{sampled}")

        kept = 0
        for ident in entities:
            try:
                entry_id, entity_id = ident.split("_")
            except ValueError:
                continue
            regions = rcsb.entity_alignment(entry_id, entity_id, acc, cache)
            ent_seq_id = rcsb.uniprot_to_entity_seq_id(regions, pos)
            if ent_seq_id is None:
                continue          # this construct doesn't cover the residue
            for asym_id in rcsb.entity_asym_ids(entry_id, entity_id, cache):
                auth_chain, mapping = rcsb.instance_auth_mapping(entry_id, asym_id, cache)
                auth_resseq = rcsb.entity_seq_id_to_auth(mapping, ent_seq_id)
                if auth_chain is None or auth_resseq is None:
                    continue
                rows.append({
                    "gene": gene, "uniprot": acc, "cys_uniprot": pos,
                    "drug": t["drug"],
                    "entry_id": entry_id, "entity_id": entity_id,
                    "asym_id": asym_id, "auth_asym_id": auth_chain,
                    "auth_resseq": auth_resseq,
                })
                kept += 1
        print(f"  -> {kept} chains cover the site")

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else
                                ["gene", "uniprot", "cys_uniprot", "drug",
                                 "entry_id", "entity_id", "asym_id", "auth_asym_id", "auth_resseq"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nwrote {args.out} ({len(rows)} chains)")


if __name__ == "__main__":
    main()
