# CysDB ligandability model — W1: data

## Training set

CysDB (Boatner et al. 2023, *Cell Chem Biol* 30:683-698.e3,
[10.1016/j.chembiol.2023.04.004](https://doi.org/10.1016/j.chembiol.2023.04.004)),
supplements Table S1 (`NIHMS1893018-supplement-1.xlsx`) and Data S2
(`NIHMS1893018-supplement-2.xlsx`). Neither can be fetched by program: PMC serves
them only to a browser and Europe PMC refuses them (`Article with id PMC10510411
is not open access one`), so both were downloaded by hand.

Data S2's `Ligandable Dataset` sheet holds **43,475 cysteines, each with at least
one quantified competition ratio**, across 1,000 compound columns. That is the
paper's own quantified count, and it settles the negative-label question: a
negative here is a site that was measured and did not compete, not a site nobody
looked at.

| | count |
| --- | ---: |
| quantified cysteines | 43,475 |
| ligandable (positives) | 9,246 |
| measured, not ligandable (true negatives) | 34,229 |
| positive rate | 21.3% |
| distinct proteins | 9,714 |

The 19,413 cysteines in Table S1 without a quantified ratio are dropped. Keeping
them as negatives, as the naive 62,888-row table invites, would train the model
on "has anyone measured this?" instead of "can this be drugged?".

## A bug in the published database

`yang_wang` and `kuljanin_gygi` appear in Table S1's `ligandable_datasets` on
exactly the same 5,457 cysteines and never independently, and at the protein
level on exactly the same 2,617 proteins — although the two studies differ
completely in coverage. Two independent studies cannot agree perfectly and never
disagree.

The cause is in the published build pipeline, `6_merge_ligandability.ipynb`:

```python
dia_df = pd.read_csv('yang_ligandable_dataset.csv')                               # cell 15
new_dia_df = slcabpp_df.rename(columns={'ligandable': 'yang_wang_ligandable'})    # cell 25
```

Cell 25 renames `slcabpp_df`, the Kuljanin frame, where it should rename
`dia_df`; after cell 15 `dia_df` is never used again.

**Data S2 is unaffected, and confirms it.** Its own `yang_wang` flag marks 523
cysteines, not 5,457. Recomputing that call from Yang's own 24 compound columns,
at the published threshold of R > 4 in at least 2 compounds, reproduces 523
exactly. The same recomputation reproduces `cao_backus`, `kuljanin_gygi` and
`yan_backus` exactly too, and `backus_cravatt` to within 24 of 43,475 rows, which
is independent evidence that the threshold rules were read correctly.

All 523 of Yang's real calls are accounted for in Table S1:

- **273** carry `ligandable = yes` with an empty `ligandable_datasets` — Yang's
  calls with their source stripped off. All 273 are among the 523.
- **250** are positives that another study also called, so Yang's contribution is
  masked by that study's label.

**Consequence.** Table S1 is the file most people would download for per-study
work, and its `yang_wang` attribution is Kuljanin's. Any cross-study analysis
built on it is partly comparing Kuljanin with itself. This project takes per-study
labels from Data S2 and uses Table S1 only for which studies screened a site.

## Two further cautions found on the way

**Data S2's compound columns are partial.** For `cao_backus`, every cysteine with
a ratio is a positive (908 of 908), so the number of compounds carrying a ratio
cannot serve as a per-study screening denominator. Screening counts come from
Table S1's `identified_datasets` instead.

**One study dominates.** Of the 1,000 compound columns, **858 are Kuljanin's**;
Backus has 86, Yang 24, Vinogradova 21, Cao 10, and Yan 1. CysDB's ligandability
labels are, to a first approximation, Kuljanin's labels. The W4 cross-study
transfer experiment is in practice "Kuljanin versus everyone else", and should be
reported that way rather than as six symmetric studies.

## What the data already shows

![W1 EDA](cysdb_w1_eda.png)

**(a)** Positive rate per study, 95% Wilson intervals; numerators from Data S2,
denominators from Table S1. It spans 1.3% (Yan) to 17.8% (Kuljanin), a 14-fold
range on nominally similar competition-ratio thresholds. Yang sits at 6.1%;
Table S1 would place it at 60%. **(b)** Of the 25,720 cysteines screened by two or
more studies, 6,431 (25.0%) get conflicting calls, and only 138 are called
ligandable by every study that screened them. **(c)** Across all 43,475, the
chance of a ligandable label rises monotonically from 13.9% at one identifying
dataset to 70.5% at nine — the coverage leak, visible before any model is fitted.
**(d)** Quantified cysteines per protein over 9,714 proteins; median 3, maximum
66, x-axis truncated at 40.

Panel (b) is the W4 cross-study experiment's premise: with a quarter of shared
sites in conflict, "ligandable" is not one label. Panel (c) is the W4 coverage
experiment visible in the raw data. Panel (d) sets the stakes for W3 — a median of
3 cysteines per protein means random splits will leak protein identity.

## Outputs

- `cysdb_training_labels.csv` — 43,475 rows, 20 columns. Identity
  (`proteinid`, `cysteineid`, `resid`), the label (`is_ligandable`), per-study
  corrected calls (`lig_*`) and screening (`scr_*`), `n_studies_screening`,
  `n_studies_calling_lig`, `n_identified_datasets`, `is_hyperreactive`.
- `cysdb_labels.csv` — the earlier Table S1 table, all 62,888 cysteines; kept
  because it carries the never-quantified sites and the `attribution_lost` flag.

## Into W2

The label side is finished; W2 needs structures. One thing to check first:
AlphaFold's `model_v4` path returned 403 on a HEAD request, so confirm the
current file naming with a GET before starting the bulk download.
