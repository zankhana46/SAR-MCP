# ChEMBL data-fidelity spot-check: NOT COMPLETED

Run date: 2026-11-28. `uv run validation/chembl_spotcheck.py` samples 100 rows (seed 0) and compares
pactivity / source_ref / standard_type with live ChEMBL (REST API), plus assay confidence score 9 and
target CHEMBL279, plus total-count comparisons.

**Result: 0 of 100 rows could be checked. No fidelity number exists yet.**
- `chembl_webresource_client` failed at import: `/chembl/api/data/spore` returned HTTP 500 (also `status.json`).
- Rewrote the script to use the plain REST API (activity.json worked once for a limit=1 query), but over an
  8-minute budget all 20 attempted rows failed (read timeouts / HTTP 500) and the count queries returned HTTP 500.
- Local figures only (from the parquet): 10,155 rows after dedupe, 10,296 before, 930 assays.

Re-run when the EBI API is healthy: `uv run validation/chembl_spotcheck.py`
(raise `BUDGET_S` in the script if the API is slow). Do not quote a fidelity figure until it completes.
