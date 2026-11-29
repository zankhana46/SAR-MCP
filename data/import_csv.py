"""Import YOUR OWN assay data (CSV) into the sar-mcp parquet schema. Offline, no network.

  uv run data/import_csv.py --csv my.csv --out data/mytarget.parquet \
      --id-col cmpd --smiles-col smi --assay-col assay --type-col endpoint \
      --value-col value --units-col units [--relation-col rel] [--target-col tgt --target T1]

Keeps IC50/Ki with exact ('=') values, converts to nM, computes pActivity = 9 - log10(nM),
standardizes structures (largest fragment, canonical), dedupes by (smiles, assay_id) with
the median, and prints exactly how many rows were dropped and why.
"""
import argparse
import math
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from schema import COLUMNS, validate  # noqa: E402

RDLogger.DisableLog("rdApp.*")
TO_NM = {"nm": 1.0, "um": 1e3, "µm": 1e3, "μm": 1e3, "mm": 1e6, "pm": 1e-3, "m": 1e9}
_chooser = rdMolStandardize.LargestFragmentChooser()


def standardize(smi):
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return None
    try:
        return Chem.MolToSmiles(_chooser.choose(m))
    except Exception:
        return None


def canonical_ids(g: pd.DataFrame) -> pd.DataFrame:
    """One compound_id per structure: salt/batch ids that standardize to the same SMILES collapse onto one
    id (shortest, then alphabetical), so compound_detail shows all measurements of a parent structure together."""
    n = int((g.groupby("smiles").compound_id.nunique() > 1).sum())
    if n:
        print(f"  note: {n} structures carried several compound ids; collapsed onto one id (shortest, then alphabetical)")
    rank = g.compound_id.str.len() * 10**6 + g.compound_id.rank(method="dense")   # shorter id first, then alphabetical
    best = g.assign(_r=rank).sort_values("_r").drop_duplicates("smiles").set_index("smiles").compound_id
    return g.assign(compound_id=g.smiles.map(best))


def standardize_frame(d: pd.DataFrame):
    """Standardize structures of an already-aggregated schema frame (e.g. a ChEMBL pull) and merge rows that
    collide on (smiles, assay_id) afterwards. Collisions use a replicate-weighted median-of-medians, which
    is an approximation, so the number of merged rows is reported. Returns (frame, n_unparseable, n_merged)."""
    smap = {s: standardize(s) for s in d.smiles.unique()}
    d = d.assign(smiles=d.smiles.map(smap))
    bad = int(d.smiles.isna().sum())
    d = d[d.smiles.notna()]
    n0 = len(d)
    g = d.groupby(["smiles", "assay_id"], as_index=False).agg(
        compound_id=("compound_id", "first"), target_id=("target_id", "first"),
        standard_type=("standard_type", "first"), pactivity=("pactivity", "median"),
        assay_type=("assay_type", "first"), source_ref=("source_ref", "first"),
        standard_units=("standard_units", "first"), n_measurements=("n_measurements", "sum"),
        standard_value=("standard_value", "median"))
    rep = g.n_measurements > 1
    g.loc[rep, "standard_value"] = 10 ** (9 - g.loc[rep, "pactivity"])
    g = canonical_ids(g)
    return validate(g[list(COLUMNS)]), bad, n0 - len(g)


def build(df, a):
    drops = Counter()
    n0 = len(df)
    g = lambda c, default=None: df[c] if c else pd.Series([default] * len(df), index=df.index)  # noqa: E731
    out = pd.DataFrame({
        "compound_id": df[a.id_col].astype(str), "smiles": df[a.smiles_col],
        "assay_id": df[a.assay_col].astype(str), "standard_type": df[a.type_col].astype(str).str.strip(),
        "value": pd.to_numeric(df[a.value_col], errors="coerce"),
        "units": df[a.units_col].astype(str).str.strip(),
        "relation": g(a.relation_col, "=").astype(str).str.strip(),
        "target_id": g(a.target_col, a.target).astype(str),
        "assay_type": g(a.assay_type_col, "NA").astype(str), "source_ref": g(a.source_col, "NA").astype(str)})
    types = {t.lower() for t in a.types}

    def keep(mask, why):
        nonlocal out
        drops[why] += int((~mask).sum())
        out = out[mask]

    keep(out.standard_type.str.lower().isin(types), f"endpoint not in {sorted(a.types)}")
    keep(out.relation == "=", "censored/inexact relation (not '=')")
    keep(out.value.notna() & (out.value > 0), "missing or non-positive value")
    out = out.assign(factor=out.units.str.lower().map(TO_NM))
    keep(out.factor.notna(), "unrecognized units")
    out["standard_value"] = out.value * out.factor
    smap = {s: standardize(s) for s in out.smiles.unique()}
    out["smiles"] = out.smiles.map(smap)
    keep(out.smiles.notna(), "unparseable SMILES")
    out["pactivity"] = out.standard_value.map(lambda v: 9 - math.log10(v))
    keep(out.pactivity.between(0, 14), "pActivity outside [0, 14]")
    agg = out.groupby(["smiles", "assay_id"], as_index=False).agg(
        compound_id=("compound_id", "first"), target_id=("target_id", "first"),
        standard_type=("standard_type", "first"), standard_value=("standard_value", "median"),
        pactivity=("pactivity", "median"), assay_type=("assay_type", "first"),
        source_ref=("source_ref", "first"), n_measurements=("pactivity", "size"))
    # replicates are collapsed in log space (median pActivity); keep the raw value consistent with it
    rep = agg.n_measurements > 1
    agg.loc[rep, "standard_value"] = 10 ** (9 - agg.loc[rep, "pactivity"])
    agg = canonical_ids(agg)
    agg["standard_units"] = "nM"
    return validate(agg[list(COLUMNS)]), n0, drops


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    for c in ("id", "smiles", "assay", "type", "value", "units"):
        ap.add_argument(f"--{c}-col", required=True)
    for c in ("relation", "target", "assay-type", "source"):
        ap.add_argument(f"--{c}-col")
    ap.add_argument("--target", default="TARGET", help="target_id when there is no --target-col")
    ap.add_argument("--types", nargs="+", default=["IC50", "Ki"])
    a = ap.parse_args()
    raw = pd.read_csv(a.csv)
    if a.target_col:  # one parquet per target: writes <out stem>_<target>.parquet
        for tgt, sub in raw.groupby(a.target_col):
            res, n0, drops = build(sub, a)
            p = Path(a.out).with_name(f"{Path(a.out).stem}_{tgt}.parquet")
            res.to_parquet(p, index=False)
            print(f"{tgt}: {n0} rows in -> {len(res)} out ({res.compound_id.nunique()} compounds, "
                  f"{res.assay_id.nunique()} assays) -> {p}\n  dropped: {dict(drops)}")
    else:
        res, n0, drops = build(raw, a)
        res.to_parquet(a.out, index=False)
        print(f"{n0} rows in -> {len(res)} out ({res.compound_id.nunique()} compounds, "
              f"{res.assay_id.nunique()} assays) -> {a.out}\n  dropped: {dict(drops)}")
