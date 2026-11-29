"""End-to-end importer check on real data: export a messy company-style CSV, re-import, compare."""
import argparse
import math
import random
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "data"))
PARQUET = ROOT / "data" / "CHEMBL279.parquet"


@pytest.mark.skipif(not PARQUET.exists(), reason="needs data/CHEMBL279.parquet")
def test_roundtrip_with_injected_mess():
    import import_csv
    real = pd.read_parquet(PARQUET).sample(3000, random_state=0).reset_index(drop=True)
    rng = random.Random(0)
    rows = []
    for r in real.itertuples():
        unit, v = rng.choice([("nM", r.standard_value), ("uM", r.standard_value / 1e3), ("pM", r.standard_value * 1e3)])
        rows.append((r.compound_id, r.smiles + (".[Na+]" if rng.random() < 0.05 else ""), r.assay_id, r.standard_type, v, unit, "="))
    n_real = len(rows)
    n_cens, n_bad, n_endpoint = 60, 40, 30
    for i in range(n_cens):   # censored rows must be dropped
        rows.append((f"X{i}", "CCO", "ASSAY_X", "IC50", 10, "nM", ">"))
    for i in range(n_bad):    # unparseable structures must be dropped
        rows.append((f"B{i}", "not_a_smiles", "ASSAY_X", "IC50", 10, "nM", "="))
    for i in range(n_endpoint):  # other endpoints must be dropped
        rows.append((f"E{i}", "CCN", "ASSAY_X", "EC50", 10, "nM", "="))
    raw = pd.DataFrame(rows, columns=["cid", "smi", "assay", "ep", "val", "unit", "rel"])
    a = argparse.Namespace(id_col="cid", smiles_col="smi", assay_col="assay", type_col="ep", value_col="val",
                           units_col="unit", relation_col="rel", target_col=None, assay_type_col=None,
                           source_col=None, target="CHEMBL279", types=["IC50", "Ki"])
    out, n0, drops = import_csv.build(raw, a)
    assert n0 == n_real + n_cens + n_bad + n_endpoint
    assert drops["censored/inexact relation (not '=')"] == n_cens
    assert drops["unparseable SMILES"] == n_bad
    assert sum(v for k, v in drops.items() if k.startswith("endpoint")) == n_endpoint
    # every original row that survives (real assays with >=2 compounds) round-trips to the same pActivity
    got = out.set_index(["compound_id", "assay_id"]).pactivity
    ref = real.set_index(["compound_id", "assay_id"]).pactivity
    # standardization (largest fragment) can legitimately merge a salt form into its parent's row within
    # an assay; those merged rows (n_measurements > 1) are excluded from the exactness check.
    merged = out.set_index(["compound_id", "assay_id"]).n_measurements > 1
    got = got[~merged]
    common = got.index.intersection(ref.index)
    assert len(common) > 0.9 * len(ref)          # only singleton-assay rows may be dropped
    worst = max(abs(got[i] - ref[i]) for i in common)
    assert worst < 0.006, worst   # ChEMBL rounds pChEMBL to 2 decimals; anything larger is a real discrepancy
    assert not any(c.startswith(("X", "B", "E")) for c in out.compound_id)   # nothing invented
    assert not out.smiles.str.contains(r"\[Na\+\]").any()                    # salts stripped
    print(f"worst |diff|={worst:.4f}; kept {len(common)}/{len(ref)} real rows; dropped {dict(drops)}")
