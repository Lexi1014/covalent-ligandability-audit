# covalent-ligandability-audit

**When a model says a cysteine is not ligandable, is that chemistry or is it a record of
what has been measured?**

Two studies of the same question, at two scales. The first measures the structural
environment of eleven covalent drug-target cysteines across every PDB structure of each
target. The second trains a ligandability model on 35,807 cysteines from a public
chemoproteomics database and asks what it actually learned.

Both arrive at the same answer, and it is not a comfortable one.

---

# Part 1 — Eleven targets across the PDB

Covalent drugs work by forming a permanent bond to a specific cysteine — ibrutinib to BTK
C481, osimertinib to EGFR C797, sotorasib to KRAS G12C. Structure-based models of
*ligandability* generally describe a site by its pocket: how deep it is, how well lined with
greasy aromatic residues. Covalent chemistry has different requirements — the warhead does the
binding, so what matters is whether the sulfur is reachable and reactive.

This half measures both kinds of property, for eleven cysteines reported as covalent drug or
probe targets, across **every experimental structure of each target in the PDB** — 1,501
entries, 3,195 chains. No model in the loop: the same geometry is applied everywhere, so sites
can be compared on physical description alone. Approval status and the evidence behind each
residue assignment are in `targets.csv`; one row (ALK C1156) is retained as a non-covalent
control.

Measured per cysteine, per chain:

- solvent-accessible area of the reactive sulfur (SG), in the crystal and for the isolated chain
- aromatic residues (Phe/Trp/Tyr) within 6 Å
- basic residues (Arg/Lys/His) within 8 Å — a crude proxy for a lowered thiol pKa
- heavy-atom burial within 8 Å, and any ligand within 5 Å

## Three results

**Single descriptors vary enormously between targets of the same class.** Median sulfur
exposure ranges from 0.05 (ALK C1156) to 1.16 (KRAS C12) across sites conventionally grouped
together as covalent drug targets. Any analysis treating "covalent target" as a structurally
coherent category should look at this spread first.

**Pooling by chain is a trap.** The PDB is a record of what people chose to crystallise, not a
sample of protein sites: EGFR C797 contributes 489 chains and ERBB2 C805 contributes 17.
Structure-level comparisons should therefore account for the number of observations contributed
by each target.

**The p53 pair is the cleanest comparison available.** APR-246 covalently targets two co-equal
cysteines on p53, C124 and C277. In 430 chains where both were measured in the same structure,
C124 has more aromatic neighbours in 99.8% of pairs and is more buried in 85% — two sites of
the same drug on the same protein with sharply different environments.

## Why the residue mapping is the hard part

Crystal structures are numbered however the depositor chose: constructs start at residue 1, tags
shift the frame, loops go missing. Assuming "UniProt 488 is residue 488 in the file" silently
measures the wrong atom in a significant fraction of entries. `cys_ensemble/rcsb.py` maps
UniProt → entity sequence → author numbering through RCSB's SIFTS-derived alignments, per chain,
and declines to guess when the mapping is ambiguous.

The validation is visible in the output: at KRAS position 12 the pipeline reports 362 glycines,
then aspartate, valine, alanine and serine — reconstructing the codon-12 mutation spectrum
(wild-type G12 plus G12D, G12V, G12A, G12S). Sites reported as `not_cysteine` or
`residue_absent` are findings, not failures.

---

# Part 2 — A ligandability model on 35,807 cysteines

The same measurement code, pointed at AlphaFold structures for every cysteine in
[CysDB](https://doi.org/10.1016/j.chembiol.2023.04.004) with a quantified competition ratio.
The question: train a ligandability model, then find out what it learned.

**It learned how often a site has been measured.**

| features | random split | split by protein |
| --- | ---: | ---: |
| structure only (5 descriptors) | 0.273 | 0.268 |
| **coverage only (2 counts)** | **0.369** | **0.369** |
| structure + coverage | 0.395 | 0.397 |

PR-AUC, XGBoost, 5-fold cross-validation; the base rate is 0.219. Two variables containing no
chemistry — how many datasets identified the cysteine, how many studies screened it — beat all
five structural descriptors and take 61% of the combined model's importance.

The mechanism is detection opportunity, not memorisation. A cysteine screened by one study is
called ligandable 14.4% of the time; one screened by six, **55.5%**. More screens, more chances
for one of them to clear its threshold.

Three further results, each in its own report:

- **Splitting by protein costs nothing** (gap 0.004). Leakage needs something to leak, and five
  site-level geometric descriptors carry no protein identity. A null result, and the null is the
  finding.
- **Two fifths of the structural signal is disorder.** Filtering to pLDDT ≥ 90 drops the
  structural lift from +0.050 to +0.031 while leaving the coverage lift untouched. Low-confidence
  regions are solvent-exposed by construction.
- **"Ligandable" is six labels sharing a column name.** A model trained on one study's calls keeps
  20–35% of its lift on another's; three transfer pairs are negative.

**Why this matters for the stated task.** A ligandability model exists to rank cysteines nobody
has screened. For such a site both coverage counts sit at their minimum — the model's strongest
feature is constant and uninformative exactly where it would be used.

## Three bugs found on the way

Each is written up where it was found, because the method that catches them is the point.

**A published database.** In CysDB's build pipeline, `6_merge_ligandability.ipynb` cell 25
renames `slcabpp_df` where it should rename `dia_df`, so Table S1's `yang_wang` ligandability
column is a copy of Kuljanin's — identical on exactly 5,457 cysteines and 2,617 proteins, never
independent. Yang's own 523 calls survive only in the union flag; 273 of them appear with no
dataset attribution at all. Data S2 is unaffected and confirms the count.

**Two AlphaFold releases.** `model_v4` is retired and now 404s; v6 is current. v6 also stopped
fragmenting long proteins — it serves one full-length model and omits very long ones entirely,
so fragment-selection code written against the old scheme is wrong everywhere it fires.

**One of ours.** The first full run recorded 32.2% of cysteines as having no AlphaFold model.
Re-probing 60 of them serially found 55 downloadable. `download_model` treated only 404 and
429/5xx as retriable and recorded every other refusal as absence — rate limiting written down as
missing data, which is the same error this repository exists to measure. Fixed: 404 is now the
only evidence of absence, everything else retries with backoff and raises `DownloadFailed`.
The retry pass recovered 9,840 cysteines and put the true absence rate at 2.4%.

## Does dropping sites bias the labels?

Measured, not assumed. Ligandable rate with 95% Wilson intervals against the measured set's 21.9%:

| group | n | ligandable | 95% interval |
| --- | ---: | ---: | --- |
| measured | 35,807 | 21.9% | 21.5–22.3% |
| no AlphaFold model | 1,929 | 20.3% | 18.6–22.2% |
| residue mismatch | 541 | 18.7% | 15.6–22.2% |
| **isoform, skipped** | **4,572** | **16.8%** | **15.8–18.0%** |

Genuine AlphaFold absence does not bias the label. The isoform exclusion does, by about five
points, and no result here is reported without that caveat.

---

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python tests/test_measure.py                      # offline, ~2 seconds
```

Part 1, the PDB ensemble:

```bash
python scripts/01_find_structures.py --limit 5    # quick trial
python scripts/02_measure_ensemble.py
python scripts/03_summarize.py
```

Part 2, the AlphaFold measurement (needs a CysDB label table; see the W1 report):

```bash
python scripts/06_measure_alphafold.py --jobs 4 --cache ~/af_models
```

Both are resumable: API responses cache under `cache/`, PDB structures under `structures/`,
AlphaFold models wherever `--cache` points, none of them committed. Part 2 is roughly 6 GB and
two to four hours on a laptop.

| output | contents |
|---|---|
| `structure_index.csv` | every PDB chain covering a target cysteine, with its author residue number |
| `per_structure_measurements.csv` | one row per chain: exposure, neighbours, burial, bound ligand |
| `alphafold_measurements.csv` | one row per CysDB cysteine, with the status of every attempt |

## Reports

| | |
|---|---|
| `REPORT_W1.md` | CysDB label construction, the database bug, per-study thresholds |
| `REPORT_W2.md` | AlphaFold measurement, the retry bug, whether missingness biases the label |
| `REPORT_W3.md` | Models, splits, the coverage result, the disorder confounder |
| `REPORT_W4.md` | Cross-study transfer |

Figures are in `results/`.

## Tests

`tests/test_measure.py` runs offline, under pytest or as a script. It checks the
UniProt → author-numbering arithmetic against a worked example, the geometry and SASA code
against a synthetic structure with neighbours at known distances, and that a cached AlphaFold
model is read without touching the network.

## Limits

- Part 2 uses five structural descriptors. A richer feature set — pocket detection,
  conservation, secondary structure — might carry more chemistry. These results bound what
  these descriptors give, not what structure gives.
- Isoform cysteines are excluded and are five points less likely to be ligandable.
- CysDB's six source studies disagree on 25% of the sites they share. The target itself is noisy.
- Part 1 is eleven targets. The structure-count observation there is a hypothesis generated by
  n=11, not a tested claim; Part 2 is what testing it at scale looks like.

## Data

The Part 1 target list derives from materials shared by the Rosta group at UCL. Each row's drug,
cysteine position and supporting citation are in `targets.csv`, which also records approval
status and what evidence pins each residue. Structural data is from the RCSB PDB and the
AlphaFold Protein Structure Database. Labels are from CysDB (Boatner, Palafox, Schweppe &
Backus, *Cell Chem Biol* 30:683-698.e3, 2023,
[10.1016/j.chembiol.2023.04.004](https://doi.org/10.1016/j.chembiol.2023.04.004)); its app code
is AGPL-3.0 and none of it is reused here. Cysteine positions are UniProt numbering.
