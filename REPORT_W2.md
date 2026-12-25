# CysDB ligandability model — W2: structures and features

## Training table

Every one of the 43,475 quantified CysDB cysteines was looked up in its
AlphaFold model and measured with the project's existing `measure_site` code.
**35,807 cysteines on 8,301 proteins** came back measured, positive rate 21.9%.

| outcome | cysteines | share |
| --- | ---: | ---: |
| measured | 35,807 | 92.0% |
| isoform, skipped (no AlphaFold entry) | 4,572 | 10.5% of the label set |
| no AlphaFold model (genuine 404) | 1,929 | 5.0% |
| download failed after retries | 598 | 1.5% |
| residue identity mismatch | 541 | 1.4% |
| residue absent from the model | 28 | 0.1% |

AlphaFold models are single-chain, so the `*_chain` columns must equal their
complex counterparts. Across all 35,807 sites they do, with zero exceptions —
a free check on the measurement code that the PDB ensemble could not give.

## Three assumptions the data overturned

**AlphaFold v4 is retired.** Every `model_v4` URL now returns 404; v6 is
current. The version fallback caught it, and v6 is now tried first.

**v6 does not fragment long proteins.** Earlier releases split proteins over
2,700 residues into overlapping 1,400-residue fragments. v6 serves one
full-length model — A6H8Y1 arrives whole at 2,624 residues — and omits very
long proteins altogether: titin, MACF1 and dystonin return 404 for every
fragment number. The fragment-selection code written against the old scheme
was wrong for every long protein and has been removed.

**A refused download is not a missing structure.** The first full run recorded
32.2% of cysteines as `model_unavailable`. Two things showed that was false:
the same 1,770 cysteines measured in two runs disagreed on 595 of them
(33.6%), in both directions; and re-probing 60 of the "unavailable" proteins
one at a time found **55 downloadable (92%)**, only 5 genuine 404s.

The cause was in `download_model`: only 404 and 429/5xx were treated as
retriable, and any other response gave up and returned None, which the driver
recorded as "no model". Eight workers sustained over two and a half hours
rate-limited AlphaFold, and those refusals were written down as absence —
the same not-measured-is-not-negative error this project exists to measure.

Fixed: 404 is now the only evidence of absence; everything else retries with
exponential backoff and jitter and, if it still fails, raises `DownloadFailed`
and is recorded under its own status. A retry pass at three workers recovered
**9,840 cysteines**, taking the usable set from 25,967 to 35,807 and the true
absence rate from an apparent 30% to **2.4% of proteins (206)**.

## Does the missingness bias the label?

This is the question that decides whether the training set can be trusted, and
it is now measured rather than assumed. Ligandable rate with 95% Wilson
intervals, against the measured set's 21.9%:

| group | n | ligandable | 95% interval |
| --- | ---: | ---: | --- |
| measured | 35,807 | 21.9% | 21.5-22.3% |
| no AlphaFold model | 1,929 | 20.3% | 18.6-22.2% |
| download failed | 598 | 23.2% | 20.0-26.8% |
| residue mismatch | 541 | 18.7% | 15.6-22.2% |
| **isoform, skipped** | **4,572** | **16.8%** | **15.8-18.0%** |

**Genuine AlphaFold absence does not bias the label** — its interval overlaps
the measured set's. The worry that structural coverage would smuggle in the
same research-attention bias the project is about does not materialise at
2.4%.

**The isoform exclusion does.** Its interval excludes the measured rate:
isoform cysteines are about five points less likely to be ligandable, so
dropping them enriches the training set for positives. Recovering them would
need isoform sequences from UniProt and an alignment to renumber the residues;
until then this must be stated wherever the model is reported.

## What the features look like

![W2 features](w2_alphafold.png)

**(a)** Ligandable rate for the measured set and each excluded group, 95%
Wilson intervals; the dashed line is the measured rate and a bar is coloured
when its interval excludes that line. **(b)** AUC of each descriptor used
alone; below 0.5 means the lower value is the more ligandable one. **(c, d)**
pLDDT and relative sulfur exposure by label.

| descriptor | AUC alone |
| --- | ---: |
| solvent exposure | 0.587 |
| heavy atoms within 8 Å | 0.416 |
| pLDDT | 0.429 |
| basic residues within 8 Å | 0.451 |
| aromatic rings within 6 Å | 0.458 |

The strongest single descriptor reaches 0.587, and every one of them is
telling the same story: ligandable cysteines are more solvent-exposed and less
buried. That is chemically sensible — a sulfur a drug cannot reach cannot be
drugged — but it is a thin basis for prediction, and it sets the expectation
for W3: structure alone should be weak.

**One confounder to carry into W3.** Low pLDDT marks both unreliable geometry
and a more likely positive. Disordered regions are modelled with low
confidence and are solvent-exposed by construction, so part of the exposure
signal may be disorder rather than a druggable pocket. W3 should refit with
low-confidence sites removed and report whether the conclusion survives.

## Outputs

- `w3_training_table.csv` — 35,807 rows, 38 columns: identity, label,
  per-study calls and screening, the structural descriptors, pLDDT.
- `alphafold_measurements.csv` — all 38,903 attempted rows with their status,
  kept so the exclusions stay auditable.

## Into W3

The data side is finished. W3 fits logistic regression and XGBoost, compares a
random split with `GroupKFold(groups=proteinid)`, and reports PR-AUC rather
than ROC-AUC at a 21.9% positive rate. Its compute is minutes, not hours.
