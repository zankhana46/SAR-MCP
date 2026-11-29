"""Independent matched-pair finder (RDKit's rdMMPA fragmenter, no code shared with mmp.py), diffed against
mmp.find_pairs on the FULL dataset for the cores used by the eval questions.
Usage: uv run validation/mmp_bruteforce.py   -> prints a table, writes validation/mmp_bruteforce.json
Rule set mirrored: same assay; one single acyclic non-ring bond cut; core SMARTS wholly inside the shared
context fragment; |heavy-atom delta of the variable fragments| <= 3; pair identity = (assay, id_a, id_b)."""
import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMMPA

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
RDLogger.DisableLog("rdApp.*")
from mmp import find_pairs  # noqa: E402

CORES = {"quinazoline": "c1ncnc2ccccc12", "quinoline": "c1ccc2ncccc2c1", "indole": "c1ccc2[nH]ccc2c1"}
CUT = "[*]!@!=!#[*]"   # any acyclic single bond between two atoms
MAXD = 3
DF = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")


def clean(smi: str) -> tuple[str, int]:
    """Canonical smiles of a fragment with dummy labels stripped, plus its heavy-atom count."""
    m = Chem.MolFromSmiles(smi)
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
        a.SetIsotope(0) if a.GetAtomicNum() == 0 else None
    return Chem.MolToSmiles(m), sum(a.GetAtomicNum() > 0 for a in m.GetAtoms())


def one_cut_splits(mol):
    """Yield (context_mol, context_key, variable_key, variable_heavy) for every single-cut orientation."""
    for _, chains in rdMMPA.FragmentMol(mol, maxCuts=1, maxCutBonds=1000, pattern=CUT, resultsAsMols=False):
        parts = chains.split(".")
        if len(parts) != 2:
            continue
        for ctx, var in ((parts[0], parts[1]), (parts[1], parts[0])):
            ckey, _ = clean(ctx)
            vkey, vheavy = clean(var)
            yield Chem.MolFromSmiles(ckey), ckey, vkey, vheavy


def brute(smarts: str) -> set[tuple]:
    core = Chem.MolFromSmarts(smarts)
    pairs = set()
    for assay, g in DF.groupby("assay_id"):
        if len(g) < 2:
            continue
        idx = defaultdict(dict)   # context -> {compound_id: set((variable, heavy))}
        for r in g.itertuples():
            m = Chem.MolFromSmiles(r.smiles)
            if m is None or not m.HasSubstructMatch(core):
                continue
            for cmol, ckey, vkey, vh in one_cut_splits(m):
                if cmol.HasSubstructMatch(core):
                    idx[ckey].setdefault(r.compound_id, set()).add((vkey, vh))
        for members in idx.values():
            for (a, va), (b, vb) in combinations(sorted(members.items()), 2):
                if any(x[0] != y[0] and abs(x[1] - y[1]) <= MAXD for x in va for y in vb):
                    pairs.add((assay, a, b))
    return pairs


if __name__ == "__main__":
    out = {}
    pact = {(r.compound_id, r.assay_id): r.pactivity for r in DF.itertuples()}
    for name, smarts in CORES.items():
        mine_list = find_pairs(DF, smarts, MAXD)
        mine = {(p["assay_id"], *sorted((p["a"]["compound_id"], p["b"]["compound_id"]))) for p in mine_list}
        ref = brute(smarts)
        top_ref = max(ref, key=lambda k: (abs(pact[(k[1], k[0])] - pact[(k[2], k[0])]), k))
        res = {"engine_pairs": len(mine), "bruteforce_pairs": len(ref), "both": len(mine & ref),
               "engine_only": len(mine - ref), "bruteforce_only": len(ref - mine),
               "engine_top": [mine_list[0]["assay_id"], mine_list[0]["a"]["compound_id"],
                              mine_list[0]["b"]["compound_id"], abs(mine_list[0]["delta_pactivity"])],
               "bruteforce_top": [top_ref[0], top_ref[1], top_ref[2],
                                  round(abs(pact[(top_ref[1], top_ref[0])] - pact[(top_ref[2], top_ref[0])]), 3)],
               "bruteforce_only_examples": sorted(ref - mine)[:5], "engine_only_examples": sorted(mine - ref)[:5]}
        out[name] = res
        print(name, json.dumps({k: v for k, v in res.items() if "examples" not in k}))
    (ROOT / "validation" / "mmp_bruteforce.json").write_text(json.dumps(out, indent=1))
