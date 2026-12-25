#!/usr/bin/env python3
"""Step 3 — summarise across the ensemble and plot.

Writes per_target_summary.csv and two figures: sulfur exposure and aromatic
packing, per target, across every structure measured.

    python scripts/03_summarize.py --measurements per_structure_measurements.csv
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

MISSED, CAUGHT = "#3B6FD4", "#D9822B"     # CVD-validated pair; legend + labels carry identity
INK, MUTED = "#1F2328", "#6B7280"

# The lab's own index carries a `group` column splitting the targets into the
# ones its model caught and the ones it missed. The public targets.csv does
# not: that split is the lab's, and its threshold is not ours to publish. So
# every grouping here is optional — without the column the script runs, plots
# one series and says so, rather than failing on a KeyError.
GROUP_KEYS = lambda df: (["group"] if "group" in df.columns else [])


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    ok = df[df["status"] == "ok"]
    keys = ["gene", "cys_uniprot"] + GROUP_KEYS(ok)
    g = ok.groupby(keys, as_index=False).agg(
        n_chains=("entry_id", "size"),
        n_entries=("entry_id", "nunique"),
        sg_exposure_median=("sg_rel_exposure", "median"),
        sg_exposure_min=("sg_rel_exposure", "min"),
        sg_exposure_max=("sg_rel_exposure", "max"),
        aromatic_median=("n_aromatic_6A", "median"),
        basic_median=("n_basic_8A", "median"),
        with_ligand=("ligand_within_5A", lambda s: s.notna().sum()),
    )
    return g.sort_values(GROUP_KEYS(g) + ["sg_exposure_median"])


def strip_plot(ok: pd.DataFrame, column: str, xlabel: str, title: str, out: Path) -> None:
    grouped = GROUP_KEYS(ok)
    order = (ok.groupby(["gene", "cys_uniprot"] + grouped)[column].median()
               .reset_index().sort_values(grouped + [column]))
    labels, fig_h = [], max(3.0, 0.52 * len(order) + 1.6)
    fig, ax = plt.subplots(figsize=(8.2, fig_h))

    for y, row in enumerate(order.itertuples()):
        sub = ok[(ok["gene"] == row.gene) & (ok["cys_uniprot"] == row.cys_uniprot)]
        colour = CAUGHT if not grouped else (MISSED if row.group == "missed" else CAUGHT)
        jitter = (pd.Series(range(len(sub))) % 7 - 3) / 26.0
        ax.scatter(sub[column], [y] * len(sub) + jitter, s=26, alpha=0.5,
                   color=colour, edgecolors="white", linewidths=0.6, zorder=2)
        median = sub[column].median()
        ax.scatter([median], [y], marker="|", s=420, color=colour, linewidths=2.4, zorder=3)
        ax.annotate(f"{median:g}", (median, y), textcoords="offset points",
                    xytext=(0, 11), ha="center", fontsize=8.5, color=MUTED)
        labels.append(f"{row.gene} C{row.cys_uniprot}  (n={len(sub)})")

    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(labels, fontsize=9.5, color=INK)
    ax.set_xlabel(xlabel, fontsize=10, color=INK)
    ax.set_title(title, fontsize=11.5, color=INK, loc="left", pad=14)
    ax.grid(axis="x", color="#E5E7EB", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#D1D5DB")
    ax.tick_params(colors=MUTED, length=0)

    if grouped:
        handles = [plt.Line2D([], [], marker="o", linestyle="", color=MISSED,
                              label="missed by the model"),
                   plt.Line2D([], [], marker="o", linestyle="", color=CAUGHT,
                              label="caught by the model")]
        ax.legend(handles=handles, fontsize=9, frameon=False, ncol=2,
                  loc="upper center", bbox_to_anchor=(0.5, -0.16 / (fig_h / 6)))
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    print(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--measurements", default="per_structure_measurements.csv")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    (outdir / "plots").mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.measurements)
    ok = df[df["status"] == "ok"].copy()
    if ok.empty:
        raise SystemExit("no successfully measured sites — check step 2 output")

    if "group" not in ok.columns:
        print("note: the index carries no 'group' column, so every target is "
              "plotted as one series\n")
    summary = summarise(df)
    summary.to_csv(outdir / "per_target_summary.csv", index=False)
    print(f"wrote {outdir / 'per_target_summary.csv'}\n")
    print(summary.to_string(index=False))

    strip_plot(ok, "sg_rel_exposure", "solvent exposure of the cysteine sulfur (SG)",
               "Is the reactive sulfur more exposed in the cysteines the model misses?",
               outdir / "plots" / "sg_exposure_by_target.png")
    strip_plot(ok, "n_aromatic_6A", "aromatic residues (Phe/Trp/Tyr) within 6 Å of SG",
               "Do the missed cysteines lack the aromatic cluster the model looks for?",
               outdir / "plots" / "aromatic_packing_by_target.png")

    # the status ledger matters as much as the measurements
    print("\nstatus breakdown:")
    print(df["status"].value_counts().to_string())


if __name__ == "__main__":
    main()
