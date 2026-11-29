# sar-mcp: validation report

Measured 2026-11-28 on a MacBook Air (8 cores). Every figure below was produced by a script in this repo
(`tests/`, `validation/`, `bench/`, `evals/`). Section 6 lists what is **not** verified; read it before
presenting.

## 1. What it is
An MCP server giving an LLM three tools over a local assay table: `substructure_search`, `matched_pairs`
(same-assay single-cut MMPs), `compound_detail`. Every number carries its `compound_id` and `assay_id`.
Runs offline at query time; results are cached on disk.

Demo dataset: ChEMBL VEGFR2 (CHEMBL279), IC50/Ki, exact values, single-protein assays:
**10,122 rows, 7,608 compounds, 930 assays, 687 source documents** (9,655 IC50, 467 Ki; pActivity 4.0-10.7).
Only 592 of the 930 assays contain 2+ compounds (median 3), so those are the only ones that can yield pairs.

## 2. Matched-pair correctness (independent checks)

**Precision, raw-data check** (`validation/mmp_validation.py`): 5,541 sampled pairs across three cores, each
re-verified from the parquet: core present in both compounds, both rows exist in the stated assay, stored
values and delta equal the source, variable fragments differ, heavy-atom delta correct.

| core | pairs | sampled | all checks pass | pass, ignoring stereo |
|---|---|---|---|---|
| quinazoline | 21,422 | 2,000 | 1,982 | 2,000 |
| quinoline | 1,541 | 1,541 | 1,540 | 1,541 |
| indole | 2,326 | 2,000 | 1,958 | 2,000 |

Re-attaching the context to each variable fragment reproduces both molecules exactly in 98.9% (strict: 5,480 of 5,541) and
100% (ignoring stereo) of pairs. The strict misses are all stereocentres next to the cut: the transformation
string does not encode stereo at the attachment point.

**Against a reference implementation** (mmpdb 3.1.6, single cut, same assay, heavy-atom delta <= 3, generic
core, 15 largest assays, 2,205 compounds):

| | pairs |
|---|---|
| mmpdb | 239,623 |
| this engine | 241,141 |
| both | 239,623 |

**Recall 100%** (every mmpdb pair is found). **Precision 99.4%**: all 1,518 pairs found only by this engine
involve isotope-labelled compounds (e.g. OCD3 vs OCH3); mmpdb does not report them and the mechanism was not
investigated. Whether such pairs are wanted is a policy choice.

How we got there (an earlier run on un-standardized data gave recall 75.6%; all 59,878 missed pairs involved
salt-form SMILES. Standardizing structures closed the gap, which is why the pipeline now does it).

## 3. Data-pipeline checks (`tests/`, 11 tests, all passing)
- **CSV importer round trip** (3,000 real rows exported as a messy CSV: mixed nM/uM/pM units, 5% salts,
  60 censored rows, 40 invalid SMILES, 30 other endpoints). Every injected bad row was dropped with exact
  counts; 3,000/3,000 real rows survived; worst pActivity difference after the unit round trip **0.0055**
  (ChEMBL rounds pChEMBL to 2 decimals); nothing invented; salts stripped.
- **Fidelity against live ChEMBL** (`validation/chembl_spotcheck.py`, seed 0): 100 random rows re-queried from
  the ChEMBL API. **100/100** matched on value, source document, standard type, assay confidence 9 and target;
  0 mismatches, 0 API failures. This is a 100-row sample, not a full audit.
- **Same-assay rule:** tests assert no pair ever joins measurements from different assays.
- **Cache:** key = tool + args + data hash + code version; repeat call 0.002 s.
- **Data bugs found and fixed by these checks:** replicate rows had raw value and pActivity inconsistent
  (136 rows; now collapsed in log space); 334 rows (3.3%) were salt/multi-fragment SMILES that pair
  detection silently skipped (now standardized; 33 rows merged); 31 structures carried several compound ids
  (collapsed to one id per structure, 7,664 -> 7,608 compounds).

## 4. Scale (`bench/scale.py`, synthetic data, worst-case core)
Synthetic series built from real molecules (chemistry not realistic: this measures speed and memory only).
Core = benzene, which matches ~98% of rows, so these are worst-case first-call times. Repeat calls hit the cache.

| rows | substructure search | matched_pairs (first call) | pairs found | peak RSS (main process) | cached call |
|---|---|---|---|---|---|
| 10,000 | 1.1 s | 9.9 s | 101,410 | 0.5 GB | 0.002 s |
| 50,000 | 6.0 s | 41.2 s | 533,445 | 1.2 GB | 0.002 s |
| 100,000 | 11.4 s | 76.9 s | 1,080,536 | 1.7 GB | 0.002 s |

Scaling is roughly linear. Selective cores (e.g. a specific scaffold) match far fewer molecules and should
be much faster, but that was not benchmarked. Load time is ~0.3 s at every size. Worker processes (up to 8)
are used for large queries and were measured at 3.3x faster than serial with identical output (measured while other jobs were using the CPUs).

## 5. Answer-level eval (`evals/`)
19 questions (10 retrieval, 5 multi-step, 4 unanswerable); ground truth computed straight from the parquet
with pandas/RDKit, not through the server. Grading is deterministic (ids + numbers within tolerance;
unanswerable = decline language and no invented decimals).

**Result: 19/19**, but read the caveats: the answers were produced by Claude in a chat session using the
tools, not by an independent harness. The author of the tools also chose the questions; they skew toward
lookups. After the final data change nine answers were regenerated from direct calls of the same tool
functions (MCP transport not re-exercised). The first run through the real MCP transport did also score
19/19 and exposed a real bug (matched_pairs output of 112k characters exceeded the client limit; cap lowered to 25).
An independent API-driven run exists in code (`run_evals.py --run`) but has **not been executed** (paid).

## 6. Not verified: do not claim
- **Full ChEMBL coverage.** The fidelity spot-check passed (section 3), but it checks rows we kept, not rows
  we may have dropped (ChEMBL has 2,000 confidence-9 assays for this target; we keep 930 after the
  IC50/Ki, exact-value filters, and the per-filter drop counts were not measured).
- **Pull script re-run.** `data/pull_chembl.py` was re-run end to end against live ChEMBL after the pipeline
  changes and reproduced the existing dataset's counts (10,122 rows, 7,608 compounds, 930 assays). Counts
  match; a row-by-row diff against the earlier file was not done.
- **Independent LLM accuracy.** No paid-API run. 19/19 above is a tool-and-grader sanity result, not a benchmark.
- **Real company data.** Never run on proprietary data. The importer is tested on a synthetic mess derived from
  ChEMBL; real exports will have surprises (assay naming, units, qualifiers).
- **What an MMP is here.** Single acyclic-bond cut only: ring changes, scaffold hops and multi-cut
  transformations are not found. Output is capped at the 25 largest-|delta| pairs per query (`n_total` shows the
  full count), which skews toward activity cliffs and possible data errors.
- **`assay_id` meaning.** The same-assay guarantee is only as good as the assay identifier: it must mean one
  protocol under fixed conditions. In ChEMBL it is a proxy, not a guarantee.
- **Scale beyond 100k rows**, selective-core timings, and multi-user/concurrent use.
- **Licensing.** The code is MIT-licensed (`LICENSE`). ChEMBL data is separate and is CC BY-SA 3.0
  (attribution + share-alike), which is why the parquet is not committed.
