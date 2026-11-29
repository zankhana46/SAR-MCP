"""Independent validation of server.find_pairs. Part A (precision) here; Part B (mmpdb recall) in
validation/mmp_recall.py. Usage: uv run validation/mmp_validation.py"""
import json
import random
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
RDLogger.DisableLog("rdApp.*")
from mmp import find_pairs  # noqa: E402

CORES = {"quinazoline": "c1ncnc2ccccc12", "quinoline": "c1ccc2ncccc2c1", "indole": "c1ccc2[nH]ccc2c1"}
N = 2000
DF = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
LOOK = {(r.compound_id, r.assay_id): r for r in DF.itertuples()}


def join(ctx_smi, var_smi):
    """Re-attach variable fragment to context by bonding the neighbours of their dummy atoms."""
    c, v = Chem.MolFromSmiles(ctx_smi), Chem.MolFromSmiles(var_smi)
    dc = [a.GetIdx() for a in c.GetAtoms() if a.GetAtomicNum() == 0]
    dv = [a.GetIdx() for a in v.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dc) != 1 or len(dv) != 1:
        return None
    nc = c.GetAtomWithIdx(dc[0]).GetNeighbors()[0].GetIdx()
    nv = v.GetAtomWithIdx(dv[0]).GetNeighbors()[0].GetIdx() + c.GetNumAtoms()
    rw = Chem.RWMol(Chem.CombineMols(c, v))
    rw.AddBond(nc, nv, Chem.BondType.SINGLE)
    for i in sorted([dc[0], dv[0] + c.GetNumAtoms()], reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return None
    return m


def flat(smi):  # stereo-insensitive canonical form
    m = Chem.MolFromSmiles(smi)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def nheavy(smi):
    return sum(1 for a in Chem.MolFromSmiles(smi).GetAtoms() if a.GetAtomicNum() > 0)


def check(p, core):
    r = dict.fromkeys(["core_a", "core_b", "rows_exist", "values_match", "reattach_a", "reattach_b",
                       "reattach_a_nostereo", "reattach_b_nostereo", "vars_differ", "heavy_delta_ok"], False)
    a, b, aid = p["a"], p["b"], p["assay_id"]
    ma, mb = Chem.MolFromSmiles(a["smiles"]), Chem.MolFromSmiles(b["smiles"])
    r["core_a"], r["core_b"] = ma.HasSubstructMatch(core), mb.HasSubstructMatch(core)
    ra, rb = LOOK.get((a["compound_id"], aid)), LOOK.get((b["compound_id"], aid))
    r["rows_exist"] = bool(ra and rb and ra.smiles == a["smiles"] and rb.smiles == b["smiles"])
    if r["rows_exist"]:
        r["values_match"] = (abs(ra.pactivity - a["pactivity"]) < 6e-4 and abs(rb.pactivity - b["pactivity"]) < 6e-4
                             and abs((rb.pactivity - ra.pactivity) - p["delta_pactivity"]) < 2e-3)
    va, vb = p["transformation"].split(">>")
    for side, v, m in (("a", va, ma), ("b", vb, mb)):
        j = join(p["context"], v)
        if j is not None:
            r[f"reattach_{side}"] = Chem.MolToSmiles(j) == Chem.MolToSmiles(m)
            r[f"reattach_{side}_nostereo"] = flat(Chem.MolToSmiles(j)) == flat(Chem.MolToSmiles(m))
    r["vars_differ"] = va != vb
    r["heavy_delta_ok"] = abs(nheavy(va) - nheavy(vb)) == p["heavy_atom_delta"] and p["heavy_atom_delta"] <= 3
    return r


if __name__ == "__main__":
    out = {}
    for name, smarts in CORES.items():
        core = Chem.MolFromSmarts(smarts)
        pairs = find_pairs(DF, smarts, 3)
        samp = random.Random(0).sample(pairs, min(N, len(pairs)))
        res = [check(p, core) for p in samp]
        counts = {k: sum(x[k] for x in res) for k in res[0]}
        counts["all_pass_strict"] = sum(all(x[k] for k in x if not k.endswith("nostereo")) for x in res)
        counts["all_pass_ignoring_stereo"] = sum(all(x[k] for k in x if k not in ("reattach_a", "reattach_b")) for x in res)
        out[name] = {"smarts": smarts, "n_pairs_total": len(pairs), "n_sampled": len(samp), "pass_counts": counts,
                     "n_distinct_assays": len({p["assay_id"] for p in pairs})}
        print(name, json.dumps(out[name]))
    (ROOT / "validation" / "partA.json").write_text(json.dumps(out, indent=1))
