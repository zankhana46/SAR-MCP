"""SAR analysis MCP server (stdio). Tools: substructure_search, matched_pairs,
compound_detail, dataset_overview. Every measurement is returned with its compound_id and assay_id."""
import functools
import hashlib
import os
from pathlib import Path

import pandas as pd
from mcp.server.fastmcp import FastMCP
from rdkit import Chem, RDLogger

from cache import cached
from mmp import find_pairs
from schema import validate

RDLogger.DisableLog("rdApp.*")
DATA_PATH = Path(os.environ.get("SAR_DATA", Path(__file__).parent / "data" / "CHEMBL279.parquet"))
MAX_PAIRS = 25       # kept small: 200 pairs (~112k chars) exceeded MCP client output limits
MAX_LIMIT = 500
MAX_SMARTS_LEN = 500

mcp = FastMCP("sar-mcp")


@functools.lru_cache(maxsize=1)
def df() -> pd.DataFrame:
    if not DATA_PATH.exists():
        raise FileNotFoundError(f"{DATA_PATH} missing. Run data/pull_chembl.py or data/import_csv.py")
    return validate(pd.read_parquet(DATA_PATH))


@functools.lru_cache(maxsize=1)
def fingerprint() -> str:
    return hashlib.sha256(DATA_PATH.read_bytes()).hexdigest()


@functools.lru_cache(maxsize=None)
def mol(smiles: str):
    return Chem.MolFromSmiles(smiles)


def _meas(r) -> dict:
    return {"compound_id": r.compound_id, "assay_id": r.assay_id, "smiles": r.smiles,
            "pactivity": round(float(r.pactivity), 3), "standard_type": r.standard_type}


def _query(smarts: str):
    if not smarts.strip():
        raise ValueError("SMARTS is empty")
    if len(smarts) > MAX_SMARTS_LEN:
        raise ValueError(f"SMARTS longer than {MAX_SMARTS_LEN} characters")
    q = Chem.MolFromSmarts(smarts)
    if q is None:
        raise ValueError(f"Invalid SMARTS: {smarts!r}")
    return q


@mcp.tool()
@cached("substructure_search", fingerprint)
def substructure_search(smarts: str, limit: int = 50) -> dict:
    """Find compounds matching a SMARTS. Returns {n_records, results:[{compound_id,
    assay_id, smiles, pactivity, standard_type}]} sorted by pActivity descending.
    n_records counts measurement rows (compound x assay), NOT distinct compounds. The ranking is
    global across assays: values from different assays are not directly comparable."""
    q, limit = _query(smarts), min(max(limit, 1), MAX_LIMIT)
    d = df()
    hits = {s for s in d.smiles.unique() if (m := mol(s)) and m.HasSubstructMatch(q)}
    sub = d[d.smiles.isin(hits)].sort_values("pactivity", ascending=False)
    return {"n_records": len(sub), "results": [_meas(r) for r in sub.head(limit).itertuples()]}


@mcp.tool()
@cached("matched_pairs", fingerprint)
def matched_pairs(smarts_core: str, max_heavy_atom_delta: int = 3) -> dict:
    """Matched molecular pairs among compounds containing the core SMARTS. A pair
    shares the same constant context and differs in one substituent (single acyclic
    bond cut). Pairs are WITHIN a single assay_id only; cross-assay deltas are never
    produced. delta_pactivity = b - a. Returns {n_total, pairs} (top-|delta| capped)."""
    _query(smarts_core)  # validates the SMARTS and its length
    if max_heavy_atom_delta < 0:
        raise ValueError("max_heavy_atom_delta must be >= 0")
    pairs = find_pairs(df(), smarts_core, max_heavy_atom_delta, mol)
    return {"n_total": len(pairs), "pairs": pairs[:MAX_PAIRS]}


@mcp.tool()
@cached("compound_detail", fingerprint)
def compound_detail(compound_id: str) -> dict:
    """Structure and every measurement for one compound (e.g. CHEMBL553), with
    assay_id, assay type, raw value + units, pActivity and source reference."""
    cid = compound_id.strip()
    d = df()
    sub = d[d.compound_id.str.upper() == cid.upper()]
    if sub.empty:
        return {"compound_id": cid, "error": "not found in local dataset"}
    smi = sub.smiles.iloc[0]
    m = mol(smi)
    return {
        "compound_id": sub.compound_id.iloc[0], "smiles": smi,
        "inchikey": Chem.MolToInchiKey(m) if m else None,
        "heavy_atoms": m.GetNumHeavyAtoms() if m else None,
        "measurements": [{
            "compound_id": r.compound_id, "assay_id": r.assay_id, "assay_type": r.assay_type,
            "standard_type": r.standard_type, "standard_value": float(r.standard_value),
            "standard_units": r.standard_units, "pactivity": round(float(r.pactivity), 3),
            "n_measurements": int(r.n_measurements),
            "source_ref": r.source_ref, "target_id": r.target_id,
        } for r in sub.itertuples()],
    }


@mcp.tool()
@cached("dataset_overview", fingerprint)
def dataset_overview() -> dict:
    """What this dataset contains, so you can tell whether a question is in scope before searching:
    targets, counts, endpoint types, assay types and the pActivity range. The extremes are returned with
    their compound_id and assay_id. Only assays with 2+ compounds can yield matched pairs."""
    d = df()
    lo, hi = d.loc[d.pactivity.idxmin()], d.loc[d.pactivity.idxmax()]
    per_assay = d.groupby("assay_id").compound_id.nunique()
    return {
        "targets": sorted(d.target_id.unique().tolist()),
        "n_records": len(d), "n_compounds": int(d.compound_id.nunique()), "n_assays": int(d.assay_id.nunique()),
        "n_source_documents": int(d.source_ref.nunique()),
        "n_assays_with_2plus_compounds": int((per_assay >= 2).sum()),
        "standard_types": {k: int(v) for k, v in d.standard_type.value_counts().items()},
        "assay_types": {k: int(v) for k, v in d.assay_type.value_counts().items()},
        "pactivity_min": {"pactivity": round(float(lo.pactivity), 3), "compound_id": lo.compound_id, "assay_id": lo.assay_id},
        "pactivity_max": {"pactivity": round(float(hi.pactivity), 3), "compound_id": hi.compound_id, "assay_id": hi.assay_id},
        "pactivity_median": round(float(d.pactivity.median()), 3),
        "note": "n_records counts compound x assay rows. Values from different assays are not directly comparable.",
    }


if __name__ == "__main__":
    mcp.run(transport="stdio")
