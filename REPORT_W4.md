# CysDB ligandability model — W4: cross-study transfer

## The result

A model trained on one study's ligandability calls keeps roughly **a fifth to a
third** of its already-small structural signal when tested on another study's
calls. "Ligandable" is not one label; it is six labels that happen to share a
column name.

Each cell reports PR-AUC minus its own test set's positive rate, because study
rates run from 1.3% to 18.1% and raw PR-AUC would not be comparable. Features
are the five structural descriptors only — the coverage counts are derived from
study membership and would make this circular.

| tested on | its own study | mean of the others | retention |
| --- | ---: | ---: | ---: |
| vinogradova_cravatt | +0.092 | +0.031 | 33% |
| kuljanin_gygi | +0.043 | +0.008 | 20% |
| backus_cravatt | +0.040 | +0.010 | 26% |
| cao_backus | +0.020 | +0.007 | 35% |
| yang_wang | +0.013 | +0.004 | 32% |
| yan_backus | +0.002 | +0.001 | n/a |

Over 24 off-diagonal cells the mean lift is **+0.009** against a diagonal mean
of **+0.041**. Three cells are negative: a model trained on one study is
slightly worse than nothing on another.

![W4 transfer](w4_transfer.png)

**(a)** Lift for every train/test pair; `n/a` marks cells left unrun because
removing the shared sites left too little to train on. **(b)** Each study's own
lift against the mean of what the other studies transfer in.

## The one pair that does transfer

Kuljanin and Vinogradova, the two best-powered studies, transfer to each other
at roughly half to full strength: Kuljanin → Vinogradova keeps 49% of
Vinogradova's own lift, and Vinogradova → Kuljanin keeps 79% of Kuljanin's.
Everywhere else transfer is close to nothing. Two studies with enough data and
comparable protocols do measure something in common; the rest either disagree
or are too thin to tell.

## Two honest caveats

**The design confounds label disagreement with population shift.** To keep the
test genuinely out of sample, training excludes every cysteine the test study
screened. Those remaining sites are, by construction, ones the test study never
looked at — so part of the drop may be a different population rather than a
different definition of ligandable. A design that trains and tests on the
shared sites only would isolate label disagreement, at the cost of no longer
being out-of-sample. Both are worth having; only the first is done here.

**yan_backus is degenerate, not informative.** At a 1.3% positive rate its own
cross-validated lift is +0.002 — there is no signal to transfer in either
direction, so its row and column say nothing about transferability.

## How this fits W1 and W3

W1 found that among 25,720 cysteines screened by two or more studies, 25% get
conflicting calls, and only 138 are called ligandable by every study that
screened them. W4 is the modelling consequence of that: if the studies disagree
on a quarter of the sites they share, a model fitted to one of them cannot be
expected to rank another's.

W3 found that the structural signal is small to begin with (+0.04 over base
rate) and that the dominant feature is measurement coverage. W4 shows that the
small part that is chemistry is also the part that does not travel.

Taken together the three weeks say the same thing from three directions: **what
CysDB most reliably encodes is which sites were measured and by whom, not which
sites are druggable.** That is a statement about the training data, not about
cysteine chemistry — the chemistry may well be learnable from a richer feature
set or a more consistent label.

## Outputs

- `w4_transfer_matrix.csv` — the 6x6 lift matrix.
