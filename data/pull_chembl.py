"""Offline step: pull one target's IC50/Ki data from ChEMBL into a parquet file.

Usage: uv run data/pull_chembl.py [--target CHEMBL279] [--out data/CHEMBL279.parquet]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
from chembl_webresource_client.new_client import new_client

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from schema import COLUMNS, validate  # noqa: E402
from import_csv import standardize_frame  # noqa: E402  (same structure standardization as the CSV importer)

DEFAULT_TARGET = "CHEMBL279"  # VEGFR2 (KDR)
FIELDS = [
    "molecule_chembl_id", "canonical_smiles", "assay_chembl_id", "assay_type",
    "standard_type", "standard_value", "standard_units", "pchembl_value",
    "document_chembl_id", "target_chembl_id",
]


def pull(target: str) -> pd.DataFrame:
    tinfo = new_client.target.get(target)
    if not tinfo or tinfo["target_type"] != "SINGLE PROTEIN":
        raise SystemExit(f"{target} is not a SINGLE PROTEIN target: "
                         f"{tinfo and tinfo['target_type']}")
    # Single-protein assays: confidence_score 9 = direct single protein target.
    assays = {a["assay_chembl_id"] for a in new_client.assay.filter(
        target_chembl_id=target, confidence_score=9).only("assay_chembl_id")}
    acts = new_client.activity.filter(
        target_chembl_id=target,
        standard_type__in=["IC50", "Ki"],
        standard_relation="=",            # exact values only; drops ">" / "<"
        pchembl_value__isnull=False,      # standardized to pChEMBL
        data_validity_comment__isnull=True,
    ).only(FIELDS)
    df = pd.DataFrame(list(acts))
    if df.empty:
        raise SystemExit(f"No activities returned for {target}")
    df = df[df["assay_chembl_id"].isin(assays) & df["canonical_smiles"].notna()].copy()
    df["pchembl_value"] = df["pchembl_value"].astype(float)
    df["standard_value"] = df["standard_value"].astype(float)
    # Dedupe by (canonical_smiles, assay_id): median over repeat measurements.
    keys = ["canonical_smiles", "assay_chembl_id"]
    g = df.groupby(keys, as_index=False)
    out = g.agg(
        molecule_chembl_id=("molecule_chembl_id", "first"),
        assay_type=("assay_type", "first"),
        standard_type=("standard_type", "first"),
        standard_value=("standard_value", "median"),
        standard_units=("standard_units", "first"),
        pchembl_value=("pchembl_value", "median"),
        document_chembl_id=("document_chembl_id", "first"),
        target_chembl_id=("target_chembl_id", "first"),
        n_measurements=("pchembl_value", "size"),
    )
    # replicates collapsed in log space (median pChEMBL); keep the raw value consistent with it
    rep = out.n_measurements > 1
    out.loc[rep, "standard_value"] = 10 ** (9 - out.loc[rep, "pchembl_value"])
    out = out.rename(columns={"assay_chembl_id": "assay_id", "molecule_chembl_id": "compound_id",
                              "canonical_smiles": "smiles", "pchembl_value": "pactivity",
                              "document_chembl_id": "source_ref", "target_chembl_id": "target_id"})
    return out[list(COLUMNS)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default=DEFAULT_TARGET)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = Path(args.out or Path(__file__).parent / f"{args.target}.parquet")
    df = pull(args.target)
    df, bad, merged = standardize_frame(df)
    print(f"standardized structures: {bad} unparseable dropped, {merged} rows merged after salt stripping")
    validate(df).to_parquet(out, index=False)
    print(f"{args.target}: {len(df)} rows, {df.compound_id.nunique()} compounds, "
          f"{df.assay_id.nunique()} assays -> {out}")
