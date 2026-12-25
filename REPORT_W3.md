# CysDB ligandability model — W3: models

## The result

A model trained on CysDB as it stands predicts, more than anything else, **how
often a cysteine has been measured** — not how druggable it is.

35,807 cysteines, 8,301 proteins, 21.9% ligandable. XGBoost, 5-fold
cross-validation, PR-AUC (the positive rate, 0.219, is the always-predict-the-rate
baseline).

| features | random split | split by protein |
| --- | ---: | ---: |
| structure only (5 descriptors) | 0.273 | 0.268 |
| **coverage only (2 counts)** | **0.369** | **0.369** |
| structure + coverage | 0.395 | 0.397 |

Two variables that contain no chemistry — how many datasets identified the
cysteine, and how many studies screened it for ligandability — beat all five
structural descriptors by a wide margin, and take 61% of the combined model's
importance.

## Three things that did not go as planned

**Splitting by protein costs nothing.** The W3 plan expected a large drop from
`GroupKFold`, on the reasoning that random folds let a model memorise proteins.
The gap is 0.004. The reason is instructive: leakage needs something to leak.
Five site-level geometric descriptors carry no protein identity, so there is
nothing for random folds to give away. The experiment has a null result, and
the null is the finding — a group split is a precaution, not a correction, when
the features are genuinely site-level.

**The coverage feature does not leak through protein identity either.** Its
gap is also zero. The counts are per-cysteine, not per-protein: two cysteines
on the same protein have different values. The leak is real but its mechanism
is **detection opportunity**, not memorisation:

| studies that screened the site | cysteines | ligandable |
| ---: | ---: | ---: |
| 1 | 11,680 | 14.4% |
| 2 | 9,542 | 17.1% |
| 3 | 6,306 | 22.5% |
| 4 | 3,954 | 28.6% |
| 5 | 2,603 | 39.6% |
| 6 | 1,722 | 55.5% |

A site screened six times is four times as likely to be called ligandable as
one screened once. More screens, more chances for one of them to clear its
threshold. The same monotone rise holds for the number of datasets that
identified the site, from 12.3% at one to 70.4% at nine.

**Most of the structural signal is disorder.** The W2 report flagged that low
pLDDT marks both unreliable geometry and a more likely positive. Refitting on
confidence-filtered subsets, reported as PR-AUC above each subset's own
positive rate:

| pLDDT filter | n | structure only | coverage only |
| --- | ---: | ---: | ---: |
| all sites | 35,807 | +0.050 | +0.150 |
| ≥ 50 | 29,685 | +0.049 | +0.155 |
| ≥ 70 | 27,560 | +0.041 | +0.155 |
| ≥ 90 | 18,765 | +0.031 | +0.154 |

The structural lift falls by 38% as the filter tightens; the coverage lift does
not move. Roughly two fifths of what the structural descriptors were
contributing came from low-confidence regions — disordered stretches that are
solvent-exposed by construction rather than druggable pockets.

## What the figure shows

![W3 results](w3_models.png)

**(a)** PR-AUC by feature set and split scheme, error bars across folds.
**(b)** Ligandable rate against each coverage count. **(c)** PR-AUC above
baseline under tightening pLDDT filters, folds grouped by protein throughout.
**(d)** XGBoost importance over all 35,807 sites.

## Why this matters for the stated task

The point of a ligandability model is to rank cysteines nobody has screened
yet. For such a site both coverage counts sit at their minimum, which is
exactly where the model has least to go on — its strongest feature is constant
and uninformative precisely where it would be used. What remains is the
structural signal, worth +0.03 to +0.05 PR-AUC over the base rate, and about
two fifths of that is disorder.

So the honest reading is not "ligandability is predictable at PR-AUC 0.40". It
is: **CysDB's labels encode measurement effort strongly and chemistry weakly,
and a model fitted to them inherits that.** The coverage features should be
quantified and then argued out of any deployed model, which is what this
report does, rather than left in to flatter the headline number.

This is the same mechanism found in the covalent-cysteine audit at n=11,
where PDB structure count separated caught from missed targets perfectly while
four physical descriptors separated them at chance. Here it is at n=35,807.

## Limits

- Isoform cysteines (4,572) are excluded and are 5 points less likely to be
  ligandable, so the training set is slightly enriched for positives.
- Five structural descriptors is a thin feature set. A richer one — pocket
  detection, conservation, secondary structure, neighbouring residue identity —
  might carry more chemistry. This result bounds what these descriptors give,
  not what structure gives.
- Labels come from six studies whose thresholds differ and which disagree on
  25% of shared sites (W1). The target itself is noisy.

## Outputs

- `w3_training_table.csv` — the 35,807-row modelling table.
- `w3_baseline_results.csv`, `w3_feature_sets.csv` — the cross-validation numbers.
