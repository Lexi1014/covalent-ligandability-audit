#!/usr/bin/env python3
"""Step 5 - does the p53 paired result survive restricting each site to its own chain?

The paired C124 / C277 comparison is the project's cleanest internal control:
two cysteines of the same drug on the same protein, measured in the same
structures, so between-protein confounds cancel. But the measurements it used
were taken over the whole deposited asymmetric unit, and p53 is crystallised in
a range of oligomeric states and DNA complexes. Residues belonging to a
*different chain* therefore enter a site's aromatic, basic and burial counts,
and occlude its sulfur, by an amount that depends on the crystal form rather
than on the cysteine.

This script recomputes the same comparison with the environment restricted to
the cysteine's own chain, and prints both side by side.

Two modes, chosen automatically:

  * An OLD measurements file (no *_chain neighbour columns) still contains
    `sg_sasa_chain`, which measure.py computed and never used. So the EXPOSURE
    half of the claim can be rechecked immediately, with no re-download.
  * A NEW file produced by the patched measure.py also carries chain-only
    aromatic / basic / burial counts, and all four measurements are rechecked.

    python scripts/05_chain_scope_check.py --measurements per_structure_measurements.csv
"""
import argparse
from pathlib import Path

import pandas as pd

SG_REF_SASA = 46.0


def paired(df: pd.DataFrame, gene: str, a: int, b: int) -> pd.DataFrame:
    """Chains in which BOTH cysteines were measured cleanly in the same structure."""
    ok = df[df["status"] == "ok"]
    key = ["entry_id", "auth_asym_id"]
    left = ok[(ok["gene"] == gene) & (ok["cys_uniprot"] == a)].set_index(key)
    right = ok[(ok["gene"] == gene) & (ok["cys_uniprot"] == b)].set_index(key)
    return left.join(right, lsuffix="_a", rsuffix="_b", how="inner")


def report(j: pd.DataFrame, field: str, label: str, a_name: str, b_name: str) -> None:
    ca, cb = f"{field}_a", f"{field}_b"
    if ca not in j.columns or cb not in j.columns:
        print(f"  {label:<34} - not in this file")
        return
    sub = j[[ca, cb]].dropna()
    if sub.empty:
        print(f"  {label:<34} - no paired values")
        return
    diff = sub[ca] - sub[cb]
    higher = (diff > 0).mean()
    print(f"  {label:<34} {a_name} higher in {higher:6.1%} of {len(sub):4d} pairs"
          f"   median diff {diff.median():+7.3f}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--measurements", default="per_structure_measurements.csv")
    ap.add_argument("--gene", default="TP53")
    ap.add_argument("--cys-a", type=int, default=124, help="the cysteine the model scores low")
    ap.add_argument("--cys-b", type=int, default=277, help="the cysteine the model scores high")
    args = ap.parse_args()

    path = Path(args.measurements)
    if not path.exists():
        raise SystemExit(f"{path} not found - run scripts/02_measure_ensemble.py first")
    df = pd.read_csv(path)

    # derive the chain-only exposure if an older run didn't write the column
    if "sg_rel_exposure_chain" not in df.columns and "sg_sasa_chain" in df.columns:
        df["sg_rel_exposure_chain"] = (df["sg_sasa_chain"] / SG_REF_SASA).round(4)
        print("note: sg_rel_exposure_chain derived from sg_sasa_chain (older measurements file)\n")

    has_new = "n_aromatic_6A_chain" in df.columns
    if not has_new:
        print("note: no chain-only neighbour columns in this file. The exposure comparison\n"
              "      below is complete; the aromatic / basic / burial rows need a re-run of\n"
              "      scripts/02_measure_ensemble.py with the patched measure.py.\n")

    a, b = args.cys_a, args.cys_b
    j = paired(df, args.gene, a, b)
    if j.empty:
        raise SystemExit(f"no chains contain both {args.gene} C{a} and C{b}")

    a_name, b_name = f"C{a}", f"C{b}"
    print(f"{args.gene} C{a} vs C{b}: {len(j)} chains with both measured in the same structure\n")

    print("AS PUBLISHED - environment = whole deposited asymmetric unit")
    report(j, "sg_rel_exposure", "sulfur exposure", a_name, b_name)
    report(j, "n_aromatic_6A", "aromatic residues within 6 A", a_name, b_name)
    report(j, "n_basic_8A", "basic residues within 8 A", a_name, b_name)
    report(j, "n_heavy_atoms_8A", "heavy atoms within 8 A", a_name, b_name)

    print("\nRESTRICTED - environment = the cysteine's own chain only")
    report(j, "sg_rel_exposure_chain", "sulfur exposure", a_name, b_name)
    report(j, "n_aromatic_6A_chain", "aromatic residues within 6 A", a_name, b_name)
    report(j, "n_basic_8A_chain", "basic residues within 8 A", a_name, b_name)
    report(j, "n_heavy_atoms_8A_chain", "heavy atoms within 8 A", a_name, b_name)

    if "n_chains_in_8A_shell_a" in j.columns:
        print("\nchains contributing atoms within 8 A of the sulfur (median):"
              f"  {a_name} {j['n_chains_in_8A_shell_a'].median():.0f}"
              f"   {b_name} {j['n_chains_in_8A_shell_b'].median():.0f}")

    print("\nRead it this way: a percentage that stays near its published value is a real\n"
          "difference between the two cysteines. One that moves towards 50% was a property\n"
          "of the crystal form, not of the site.")


if __name__ == "__main__":
    main()
