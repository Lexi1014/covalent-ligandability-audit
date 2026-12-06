# covalent-ensemble

**How does the structural environment of a covalent drug-target cysteine vary across the
whole Protein Data Bank?**

Covalent drugs work by forming a permanent bond to a specific cysteine — ibrutinib to BTK
C481, osimertinib to EGFR C797, sotorasib to KRAS G12C. Structure-based models of
*ligandability* generally describe a site by its pocket: how deep it is, how well lined with
greasy aromatic residues. Covalent chemistry has different requirements — the warhead does the
binding, so what matters is whether the sulfur is reachable and reactive.

This repository measures both kinds of property, for eleven cysteines reported as
covalent drug or probe targets, across **every experimental structure of each target
in the PDB** — 1,501 entries, 3,195 chains. No model in the loop: the same geometry is
applied everywhere, so sites can be compared on physical description alone. Approval status
and the evidence behind each residue assignment are in `targets.csv`; one row (ALK C1156)
is retained as a non-covalent control.

Measured per cysteine, per chain:

- solvent-accessible area of the reactive sulfur (SG), in the crystal and for the isolated chain
- aromatic residues (Phe/Trp/Tyr) within 6 Å
- basic residues (Arg/Lys/His) within 8 Å — a crude proxy for a lowered thiol pKa
- heavy-atom burial within 8 Å, and any ligand within 5 Å

## Two results worth the repository

**Single descriptors vary enormously between targets of the same class.** Median sulfur exposure ranges from 0.05 (ALK C1156) to 1.16 (KRAS C12) across sites conventionally grouped together as covalent drug targets. Any analysis treating "covalent target" as a structurally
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

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python tests/test_measure.py                       # offline, ~2 seconds
python scripts/01_find_structures.py --limit 5     # quick trial
python scripts/02_measure_ensemble.py
```

Drop `--limit` for the full ensemble: a few GB of downloads and an hour or two, resumable
(API responses cache under `cache/`, structures under `structures/`, neither committed).

| output | contents |
|---|---|
| `structure_index.csv` | every PDB chain covering a target cysteine, with its author residue number |
| `per_structure_measurements.csv` | one row per chain: exposure, neighbours, burial, bound ligand |

## Tests

`tests/test_measure.py` runs offline. It checks the UniProt → author-numbering arithmetic
against a worked example, and the geometry and SASA code against a synthetic structure with
neighbours placed at known distances.

## Data

The target list derives from materials shared by the Rosta group at UCL. Each row's drug,
cysteine position and supporting citation are in `targets.csv`, which also records approval
status and what evidence pins each residue. All structural data is from the RCSB PDB.
Cysteine positions are UniProt numbering.
