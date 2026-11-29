"""Dataset schema shared by the importers and the server. One parquet file = one target."""
import pandas as pd

COLUMNS = {   # name: description
    "compound_id": "your compound identifier (ChEMBL id for ChEMBL data)",
    "smiles": "standardized canonical SMILES",
    "assay_id": "one protocol under fixed conditions; MMPs are only formed within an assay_id",
    "target_id": "target identifier",
    "standard_type": "IC50 | Ki (or whatever you imported)",
    "standard_value": "raw value (nM)",
    "standard_units": "units of standard_value",
    "pactivity": "-log10(molar value); equals pChEMBL for ChEMBL data",
    "assay_type": "free text, e.g. B (binding) / F (functional)",
    "source_ref": "document / notebook / report the value came from",
    "n_measurements": "number of replicate rows collapsed into this row (median taken)",
}


def validate(df: pd.DataFrame) -> pd.DataFrame:
    """Cheap structural checks; raises ValueError with a clear message."""
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"dataset missing columns: {missing}. Required: {list(COLUMNS)}")
    for c in ("compound_id", "smiles", "assay_id", "pactivity"):
        if df[c].isna().any():
            raise ValueError(f"column {c!r} contains nulls")
    if not pd.api.types.is_numeric_dtype(df["pactivity"]) or not df["pactivity"].between(0, 14).all():
        raise ValueError("pactivity must be numeric within [0, 14]")
    if df.duplicated(["smiles", "assay_id"]).any():
        raise ValueError("duplicate (smiles, assay_id) rows; dedupe before loading")
    if df["target_id"].nunique() > 1:
        raise ValueError(f"file mixes targets {sorted(df['target_id'].unique())[:5]}; one file per target")
    return df
