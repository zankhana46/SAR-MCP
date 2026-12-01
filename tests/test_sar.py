"""Unit tests on a tiny synthetic dataset. Run: uv run --extra dev pytest -q"""
import math
import sys
from pathlib import Path

import pandas as pd
import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "data"))

CORE = "c1ncnc2ccccc12"
ROWS = [  # compound_id, smiles, assay, pactivity
    ("C1", "c1ccc2ncnc(Nc3ccccc3)c2c1", "A1", 6.0), ("C2", "c1ccc2ncnc(Nc3ccc(F)cc3)c2c1", "A1", 7.2),
    ("C3", "c1ccc2ncnc(Nc3ccc(Cl)cc3)c2c1", "A1", 7.9), ("C3", "c1ccc2ncnc(Nc3ccc(Cl)cc3)c2c1", "A2", 5.0),
    ("C4", "c1ccc2ncnc(Nc3ccc(F)cc3)c2c1", "A2", 5.5), ("C5", "CCO", "A1", 4.0)]


def join(ctx_smi, var_smi):
    """Re-attach a variable fragment to its context: each has one dummy atom (*) marking the cut."""
    combo = Chem.CombineMols(Chem.MolFromSmiles(ctx_smi), Chem.MolFromSmiles(var_smi))
    dummies = [a.GetIdx() for a in combo.GetAtoms() if a.GetAtomicNum() == 0]
    assert len(dummies) == 2
    nbrs = [combo.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx() for i in dummies]
    rw = Chem.RWMol(combo)
    rw.AddBond(nbrs[0], nbrs[1], Chem.BondType.SINGLE)
    for i in sorted(dummies, reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def make_df():
    d = pd.DataFrame(ROWS, columns=["compound_id", "smiles", "assay_id", "pactivity"])
    d["standard_type"], d["standard_units"], d["assay_type"] = "IC50", "nM", "B"
    d["standard_value"] = 10 ** (9 - d.pactivity)
    d["source_ref"], d["target_id"], d["n_measurements"] = "DOC1", "T1", 1
    return d


@pytest.fixture()
def server(tmp_path, monkeypatch):
    p = tmp_path / "t.parquet"
    make_df().to_parquet(p, index=False)
    monkeypatch.setenv("SAR_DATA", str(p))
    monkeypatch.setenv("SAR_CACHE_DIR", str(tmp_path / "cache"))
    for m in ("server", "cache"):
        sys.modules.pop(m, None)
    import server as s
    return s


def test_substructure_returns_ids_and_sorts(server):
    r = server.substructure_search(smarts=CORE, limit=2)
    assert r["n_records"] == 5 and len(r["results"]) == 2
    assert r["results"][0]["pactivity"] == 7.9
    assert all(x["compound_id"] and x["assay_id"] for x in r["results"])


def test_invalid_and_oversized_smarts_raise(server):
    with pytest.raises(ValueError):
        server.substructure_search(smarts="C(C")
    with pytest.raises(ValueError):
        server.substructure_search(smarts="C" * 501)


def test_pairs_never_cross_assays(server):
    pairs = server.matched_pairs(smarts_core=CORE)["pairs"]
    assert pairs, "expected pairs"
    for p in pairs:
        assert p["assay_id"] in {"A1", "A2"}
    # C3 is in A1 and A2, C4 only in A2: the A2 pair C3/C4 exists, but C2(A1)/C4(A2) must not.
    ids = {(p["assay_id"], p["a"]["compound_id"], p["b"]["compound_id"]) for p in pairs}
    assert ("A2", "C3", "C4") in ids and ("A1", "C2", "C3") in ids
    assert not any({a, b} == {"C2", "C4"} for _, a, b in ids)


def test_pair_delta_matches_data(server):
    d = make_df().set_index(["compound_id", "assay_id"]).pactivity
    for p in server.matched_pairs(smarts_core=CORE)["pairs"]:
        a, b, assay = p["a"]["compound_id"], p["b"]["compound_id"], p["assay_id"]
        assert math.isclose(p["delta_pactivity"], d[(b, assay)] - d[(a, assay)], abs_tol=1e-3)


def test_pairs_reconstruct_both_molecules(server):
    for p in server.matched_pairs(smarts_core=CORE)["pairs"]:
        ctx, (va, vb) = p["context"], p["transformation"].split(">>")
        for var, side in ((va, p["a"]), (vb, p["b"])):
            assert join(ctx, var) == Chem.MolToSmiles(Chem.MolFromSmiles(side["smiles"]))


def test_heavy_atom_window_filters(server):
    big = server.matched_pairs(smarts_core=CORE, max_heavy_atom_delta=3)["n_total"]
    zero = server.matched_pairs(smarts_core=CORE, max_heavy_atom_delta=0)["n_total"]
    assert zero < big


def test_compound_detail(server):
    r = server.compound_detail(compound_id="c3")
    assert r["compound_id"] == "C3" and len(r["measurements"]) == 2
    assert {m["assay_id"] for m in r["measurements"]} == {"A1", "A2"}
    assert server.compound_detail(compound_id="NOPE")["error"]


def test_dataset_overview_counts_and_extremes_carry_ids(server):
    o = server.dataset_overview()
    assert (o["n_records"], o["n_compounds"], o["n_assays"]) == (6, 5, 2)
    assert o["n_assays_with_2plus_compounds"] == 2          # A1 has 4 compounds, A2 has 2
    assert o["pactivity_min"] == {"pactivity": 4.0, "compound_id": "C5", "assay_id": "A1"}
    assert o["pactivity_max"] == {"pactivity": 7.9, "compound_id": "C3", "assay_id": "A1"}
    assert sum(o["standard_types"].values()) == 6


def test_cache_hit_and_version_key(server, tmp_path):
    server.substructure_search(smarts=CORE, limit=3)
    files = list((tmp_path / "cache" / "substructure_search").glob("*.json"))
    assert len(files) == 1
    server.substructure_search(smarts=CORE, limit=3)
    assert len(list((tmp_path / "cache" / "substructure_search").glob("*.json"))) == 1
    server.substructure_search(smarts=CORE, limit=4)   # different args -> new entry
    assert len(list((tmp_path / "cache" / "substructure_search").glob("*.json"))) == 2


def test_schema_rejects_mixed_targets_and_dupes():
    from schema import validate
    d = make_df()
    validate(d)
    with pytest.raises(ValueError):
        validate(pd.concat([d, d.assign(assay_id="A9", target_id="T2")]))
    with pytest.raises(ValueError):
        validate(pd.concat([d, d.iloc[[0]]]))


def test_import_csv_units_censoring_and_standardize():
    import argparse
    import import_csv
    raw = pd.DataFrame({"id": ["a", "b", "c", "d", "e", "f"], "smi": ["CCO.[Na+]", "CCN", "CCC", "bad", "CCCC", "CCCCC"],
                        "assay": ["X"] * 6, "ep": ["IC50", "IC50", "IC50", "IC50", "EC50", "IC50"],
                        "val": [1, 1, 1, 1, 1, 1], "unit": ["uM", "nM", "nM", "nM", "nM", "nM"],
                        "rel": ["=", "=", ">", "=", "=", "="]})
    a = argparse.Namespace(id_col="id", smiles_col="smi", assay_col="assay", type_col="ep", value_col="val",
                           units_col="unit", relation_col="rel", target_col=None, assay_type_col=None,
                           source_col=None, target="T", types=["IC50", "Ki"])
    out, n0, drops = import_csv.build(raw, a)
    got = out.set_index("compound_id")
    assert n0 == 6 and set(got.index) == {"a", "b", "f"}
    assert got.loc["a", "smiles"] == "CCO"                      # salt stripped
    assert math.isclose(got.loc["a", "pactivity"], 6.0)         # 1 uM -> pActivity 6
    assert math.isclose(got.loc["b", "pactivity"], 9.0)         # 1 nM -> pActivity 9
    assert drops["censored/inexact relation (not '=')"] == 1 and drops["unparseable SMILES"] == 1


def test_empty_smarts_and_negative_delta_raise():
    import pytest
    import server
    with pytest.raises(ValueError):
        server.substructure_search(smarts="  ")
    with pytest.raises(ValueError):
        server.matched_pairs(smarts_core="")
    with pytest.raises(ValueError):
        server.matched_pairs(smarts_core="c1ccccc1", max_heavy_atom_delta=-1)
