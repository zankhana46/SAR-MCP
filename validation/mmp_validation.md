> **Superseded:** these numbers were measured before structure standardization was added to the data pipeline.
> Final numbers are in ../REPORT.md (recall vs mmpdb 100%, precision 99.4%).

# Matched-pair engine validation

Engine: `mmp.find_pairs` (single acyclic-bond cut, same-assay only, heavy-atom delta <= 3) on `data/CHEMBL279.parquet`.
Raw numbers: `mmp_validation.json`. Scripts: `mmp_validation.py` (Part A), `mmp_recall.py` + `mmp_disagreements.py` (Part B).

## Part A: precision (is every returned pair a real pair?)

Fixed-seed sample of up to 2000 pairs per core, each checked independently against the raw parquet.

| core | pairs total | sampled | core in both | rows+values match parquet | variable fragments differ | heavy-atom delta correct | re-attach reproduces both SMILES (exact) | same, ignoring stereo |
|---|---|---|---|---|---|---|---|---|
| quinazoline | 21,211 | 2000 | 2000 | 2000 | 2000 | 2000 | 1975 | 2000 |
| quinoline | 1,541 | 1541 | 1541 | 1541 | 1541 | 1541 | 1540 | 1541 |
| indole | 2,326 | 2000 | 2000 | 2000 | 2000 | 2000 | 1958 | 2000 |

Every sampled pair is structurally valid and its numbers match the source rows. The only strict failures (0.1-2%) are
stereochemistry: a stereocentre next to the cut is not encoded in the fragment SMILES, so re-attaching loses it.
Consequence: the transformation string does not carry stereo at the attachment point.

## Part B: recall vs mmpdb 3.1.6 (single cut, `--cut-smarts '[*]!@!=!#[*]'`, same-assay, heavy delta <= 3)

Subset: 15 largest assays, 2,894 rows, 2,214 compounds, generic core `*`.

| | pairs |
|---|---|
| mmpdb | 245,289 |
| this engine | 186,035 |
| both | 185,411 |

Recall vs mmpdb 75.6%, precision vs mmpdb 99.7%.

Every disagreement is explained:
- **All 59,878 mmpdb-only pairs involve a salt/multi-fragment SMILES** (e.g. `...c3.Cl`). mmpdb strips to the largest
  fragment; this engine skips multi-fragment entries. Excluding them: recall 100% (185,411 / 185,411).
  214 of 7,664 compounds (2.8%) in the full dataset are salts; they sit in large assays, hence the large pair share.
  The ChEMBL pull script does not standardize structures (`data/import_csv.py` does).
- **All 624 pairs found only by this engine involve isotope-labelled compounds** (`OC([2H])([2H])[2H]`), 14 compounds
  in the full dataset. mmpdb does not report them. The mechanism was not investigated.

## Not validated
Cores with 2+ cuts, pairs across assays (excluded by design), and recall on cores other than `*`.
