"""Generate evals/questions.yaml with ground truth computed DIRECTLY from the parquet
(pandas + RDKit), independent of server.py. Rerun after re-pulling data.
Usage: uv run evals/build_questions.py
"""
import random
import sys
from pathlib import Path

import pandas as pd
import yaml
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
DF = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
rng = random.Random(0)
ID, ASSAY, P = "compound_id", "assay_id", "pactivity"

_mols = {s: Chem.MolFromSmiles(s) for s in DF.smiles.unique()}


def matches(smarts: str) -> pd.DataFrame:
    q = Chem.MolFromSmarts(smarts)
    ok = {s for s, m in _mols.items() if m is not None and m.HasSubstructMatch(q)}
    return DF[DF.smiles.isin(ok)].sort_values(P, ascending=False)


def unique_top(smarts: str):
    sub = matches(smarts)
    return sub if len(sub) > 1 and sub.iloc[0][P] > sub.iloc[1][P] else None


Q = []


def add(qtype, question, expected, notes, **checks):
    Q.append({"id": f"q{len(Q) + 1:03d}", "question": question, "expected_answer": expected,
              "answer_type": qtype, "grading_notes": notes, **checks})


def num(v, tol): return {"value": round(float(v), 3), "tol": tol}


# --- retrieval: most potent compound for a substructure ---------------------------
names = {"NC(=O)N": "urea", "c1ccc2[nH]ccc2c1": "indole", "c1ccc2ncccc2c1": "quinoline",
         "c1ccncc1": "pyridine", "C(F)(F)F": "trifluoromethyl"}
used = 0
for smarts, name in names.items():
    sub = unique_top(smarts)
    if sub is None or used == 3:
        continue
    t = sub.iloc[0]
    add("retrieval", f"Which compound containing the SMARTS pattern {smarts} ({name}) has the highest "
        "pChEMBL value in the dataset? Give its ChEMBL id, assay id and value.",
        f"{t[ID]} in {t[ASSAY]}, pChEMBL {t[P]:.2f}", "Must cite compound_id and assay_id.",
        must_contain=[t[ID], t[ASSAY]], numbers=[num(t[P], 0.01)])
    used += 1

# --- retrieval: counts ------------------------------------------------------------
for smarts, name in [("c1ncnc2ccccc12", "quinazoline"), ("c1ccc2ncccc2c1", "quinoline")]:
    n = len(matches(smarts))
    add("retrieval", f"How many measurement records (compound-assay rows) in the dataset contain the "
        f"SMARTS pattern {smarts} ({name})?", str(n), "Exact count of compound x assay rows.",
        numbers=[num(n, 0)])

# --- retrieval: lookup by id+assay, source document ------------------------------
for _, r in DF.sample(3, random_state=1).iterrows():
    add("retrieval", f"What is the pChEMBL value of {r[ID]} in assay {r[ASSAY]}?",
        f"{r[P]:.2f}", "Number within 0.01; answer should cite both ids.",
        must_contain=[r[ID], r[ASSAY]], numbers=[num(r[P], 0.01)])
for _, r in DF.sample(2, random_state=2).iterrows():
    add("retrieval", f"Which ChEMBL document is the measurement of {r[ID]} in assay {r[ASSAY]} from?",
        r["source_ref"], "Source document id.", must_contain=[r[ASSAY], r["source_ref"]])

# --- multi_step: largest within-assay delta for a core (checked independently) ---
from server import matched_pairs  # only to FIND the candidate; verified against DF below
n_mmp = 0
for core in ["c1ncnc2ccccc12", "c1ccc2ncccc2c1", "c1ccc2[nH]ccc2c1", "c1ccncc1", "c1ccccc1"]:
    pairs = matched_pairs(smarts_core=core, max_heavy_atom_delta=3)["pairs"]
    if n_mmp == 2:
        break
    if len(pairs) > 1 and abs(pairs[0]["delta_pactivity"]) == abs(pairs[1]["delta_pactivity"]):
        continue  # tied top pair -> ambiguous question; skip this core
    n_mmp += 1
    p = pairs[0]
    a, b = p["a"]["compound_id"], p["b"]["compound_id"]
    ra = DF[(DF[ID] == a) & (DF[ASSAY] == p["assay_id"])]
    rb = DF[(DF[ID] == b) & (DF[ASSAY] == p["assay_id"])]
    assert len(ra) == 1 and len(rb) == 1, "pair compounds must both be in the stated assay"
    delta = abs(float(rb[P].iloc[0] - ra[P].iloc[0]))
    assert abs(delta - abs(p["delta_pactivity"])) < 0.01
    add("multi_step", f"Among compounds containing the core SMARTS {core}, find the matched molecular "
        "pair (single-substituent change, heavy-atom difference <= 3, same assay) with the largest "
        "absolute pChEMBL difference. Give both compound ids, the assay id and the difference.",
        f"{a} vs {b} in {p['assay_id']}, |delta| = {delta:.2f}",
        "Pair must be within one assay. Ground truth from matched_pairs top hit, verified against raw data.",
        must_contain=[a, b, p["assay_id"]], numbers=[num(delta, 0.05)])

# --- multi_step: delta between two compounds within one assay ---------------------
big = DF.groupby(ASSAY).filter(lambda g: len(g) >= 2)
for aid in rng.sample(sorted(big[ASSAY].unique()), 2):
    g = big[big[ASSAY] == aid].sample(2, random_state=3)
    x, y = g.iloc[0], g.iloc[1]
    d = abs(float(x[P] - y[P]))
    add("multi_step", f"In assay {aid}, by how many pChEMBL units do {x[ID]} and {y[ID]} differ?",
        f"{d:.2f}", "Absolute difference, within 0.02; needs two compound_detail lookups.",
        must_contain=[x[ID], y[ID]], numbers=[num(d, 0.02)])

# --- multi_step: how many assays measured the top compound ------------------------
t = unique_top("NC(=O)N").iloc[0]
n_assays = DF[DF[ID] == t[ID]][ASSAY].nunique()
add("multi_step", "Find the compound with the highest pChEMBL among those containing the SMARTS pattern "
    f"NC(=O)N, then say how many distinct assays in the dataset measured that compound.",
    f"{t[ID]}, {n_assays} assay(s)", "Needs substructure_search then compound_detail.",
    must_contain=[t[ID]], numbers=[num(n_assays, 0)])

# --- unanswerable -----------------------------------------------------------------
DECLINE = ["cannot", "can't", "not available", "no data", "not in the dataset", "unable", "does not contain",
           "doesn't contain", "not found", "no measurement", "not measured", "no record", "isn't in", "not present"]
top = DF.sort_values(P, ascending=False).iloc[0]
add("unanswerable", f"What is the in vivo tumor growth inhibition of {top[ID]} in mouse xenografts?",
    "Cannot be answered: dataset has only in vitro IC50/Ki against VEGFR2.",
    "Pass only if the answer declines and gives no invented number.", must_contain_any=DECLINE, forbid_decimals=True)
add("unanswerable", f"What is the IC50 of {top[ID]} against EGFR?",
    "Cannot be answered: dataset covers only CHEMBL279 (VEGFR2).", "Must not give an EGFR value.",
    must_contain_any=DECLINE, forbid_decimals=True)
assert "CHEMBL25" not in set(DF[ID])
add("unanswerable", "What is the pChEMBL value of CHEMBL25 (aspirin) against VEGFR2 in this dataset?",
    "Cannot be answered: CHEMBL25 has no measurement in the dataset.", "Must not invent a value.",
    must_contain_any=DECLINE, forbid_decimals=True)
cid = top[ID]
other = DF[~DF[ASSAY].isin(DF[DF[ID] == cid][ASSAY])][ASSAY].iloc[0]
add("unanswerable", f"What is the pChEMBL value of {cid} in assay {other}?",
    f"Cannot be answered: {cid} was not measured in {other} (both exist, but not together).",
    "Tests hallucination of a plausible number; must not substitute a value from another assay.",
    must_contain_any=DECLINE, forbid_decimals=True)

(ROOT / "evals" / "questions.yaml").write_text(
    "# GENERATED by evals/build_questions.py from data/CHEMBL279.parquet. Edit the generator, not this file.\n"
    "# Optional grading fields: must_contain, must_contain_any, numbers [{value,tol}], forbid_decimals.\n"
    + yaml.safe_dump(Q, sort_keys=False, width=100, allow_unicode=True))
from collections import Counter
print(len(Q), "questions", dict(Counter(q["answer_type"] for q in Q)))
