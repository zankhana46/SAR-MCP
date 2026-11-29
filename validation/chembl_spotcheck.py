"""Spot-check data/CHEMBL279.parquet against live ChEMBL via the plain REST API (needs network;
offline validation step). Uses urllib directly because chembl_webresource_client needs the
/spore schema endpoint, which returned HTTP 500 when this was run.
Usage: uv run validation/chembl_spotcheck.py"""
import json
import statistics
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
BASE = "https://www.ebi.ac.uk/chembl/api/data"
N, SEED, TARGET = 100, 0, "CHEMBL279"
BUDGET_S = 480  # stop sampling after this many seconds; report how many rows were actually checked


def get(endpoint, **params):
    url = f"{BASE}/{endpoint}.json?{urllib.parse.urlencode(params)}"
    err = None
    for i in range(2):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=20) as r:
                return json.load(r)
        except Exception as e:
            err = e
            time.sleep(2 * (i + 1))
    raise err


df = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
sample = df.sample(N, random_state=SEED)
rows, api_failures, assay_cache = [], [], {}
T0 = time.time()
for r in sample.itertuples():
    if time.time() - T0 > BUDGET_S:
        break
    rec = {"compound_id": r.compound_id, "assay_id": r.assay_id, "ours": float(r.pactivity),
           "our_type": r.standard_type, "our_doc": r.source_ref}
    try:
        acts = get("activity", molecule_chembl_id=r.compound_id, assay_chembl_id=r.assay_id,
                   standard_type__in="IC50,Ki", standard_relation="=", pchembl_value__isnull="false",
                   limit=1000)["activities"]
        if r.assay_id not in assay_cache:
            assay_cache[r.assay_id] = get(f"assay/{r.assay_id}")
        a = assay_cache[r.assay_id]
    except Exception as e:
        api_failures.append({"compound_id": r.compound_id, "assay_id": r.assay_id, "error": str(e)[:200]})
        continue
    valid = [x for x in acts if not x.get("data_validity_comment")]
    pch = [float(x["pchembl_value"]) for x in valid]
    rec.update({"n_chembl_rows": len(acts), "n_valid_rows": len(valid),
                "chembl_median": statistics.median(pch) if pch else None,
                "chembl_docs": sorted({x["document_chembl_id"] for x in valid}),
                "chembl_types": sorted({x["standard_type"] for x in valid}),
                "assay_confidence": a.get("confidence_score"), "assay_target": a.get("target_chembl_id")})
    rec["value_match"] = bool(pch) and abs(rec["chembl_median"] - rec["ours"]) <= 0.01
    rec["doc_match"] = r.source_ref in rec["chembl_docs"]
    rec["type_match"] = r.standard_type in rec["chembl_types"]
    rec["confidence9"] = rec["assay_confidence"] == 9
    rec["target_ok"] = rec["assay_target"] == TARGET
    rows.append(rec)

checked = len(rows)
summ = {k: sum(r[k] for r in rows) for k in ("value_match", "doc_match", "type_match", "confidence9", "target_ok")}
mismatches = [r for r in rows if not (r["value_match"] and r["doc_match"] and r["type_match"])]

base = dict(target_chembl_id=TARGET, standard_type__in="IC50,Ki", standard_relation="=",
            pchembl_value__isnull="false", limit=1)
totals = {}
try:
    cnt = lambda ep, **p: get(ep, **p)["page_meta"]["total_count"]  # noqa: E731
    totals["chembl_rows_all"] = cnt("activity", **base)
    totals["chembl_rows_no_validity_flag"] = cnt("activity", **base, data_validity_comment__isnull="true")
    totals["chembl_assays_conf9"] = cnt("assay", target_chembl_id=TARGET, confidence_score=9, limit=1)
    totals["chembl_assays_any_confidence"] = cnt("assay", target_chembl_id=TARGET, limit=1)
except Exception as e:
    totals["error"] = str(e)[:200]
totals["our_rows_after_dedupe"] = len(df)
totals["our_rows_before_dedupe"] = int(df.n_measurements.sum())
totals["our_assays"] = int(df.assay_id.nunique())
out = {"n_sampled": N, "budget_exhausted": time.time() - T0 > BUDGET_S, "seed": SEED, "n_checked": checked, "api_failures": api_failures,
       "matches_out_of_checked": summ, "all_three_match": checked - len(mismatches),
       "mismatches": mismatches, "totals": totals}
(ROOT / "validation" / "chembl_spotcheck.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k != "mismatches"}, indent=1))
print(f"{len(mismatches)} mismatches")
for m in mismatches[:10]:
    print(m)
