"""Categorize Part B disagreements. Re-uses the newest mmpdb index left in the temp dir by mmp_recall.py."""
import glob
import json
import os
import re
import sqlite3
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
RDLogger.DisableLog("rdApp.*")
from mmp import find_pairs  # noqa: E402

DF = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
sub = DF[DF.assay_id.isin(DF.assay_id.value_counts().head(15).index)].reset_index(drop=True)
db = max(glob.glob(os.path.join(os.environ.get("TMPDIR", "/tmp"), "mmp_*", "i.mmpdb")), key=os.path.getmtime)
con = sqlite3.connect(db)
rows = con.execute("""SELECT DISTINCT c1.public_id, c2.public_id, s1.num_heavies, s2.num_heavies
  FROM pair p JOIN compound c1 ON c1.id=p.compound1_id JOIN compound c2 ON c2.id=p.compound2_id
  JOIN rule_environment re ON re.id=p.rule_environment_id JOIN rule r ON r.id=re.rule_id
  JOIN rule_smiles s1 ON s1.id=r.from_smiles_id JOIN rule_smiles s2 ON s2.id=r.to_smiles_id""").fetchall()
assays = sub.groupby("compound_id").assay_id.apply(set).to_dict()
ref = {(assay, *sorted((a, b))) for a, b, na, nb in rows if abs(na - nb) <= 3 for assay in assays[a] & assays[b]}
mine = {(p["assay_id"], p["a"]["compound_id"], p["b"]["compound_id"]) for p in find_pairs(sub, "*", 3)}
smi = dict(zip(sub.compound_id, sub.smiles))
salt = lambda c: "." in smi[c]  # noqa: E731
iso = lambda c: bool(re.search(r"\[\d+[A-Z][a-z]?", smi[c]))  # noqa: E731


def cat(k, other):
    _, a, b = k
    if salt(a) or salt(b):
        return "involves a salt/multi-fragment SMILES"
    if iso(a) or iso(b):
        return "involves an isotope-labelled compound"
    return "other"


res = {"db": db, "mmpdb_pairs": len(ref), "mine_pairs": len(mine), "both": len(ref & mine),
       "mmpdb_only_by_cause": dict(Counter(cat(k, 0) for k in ref - mine)),
       "mine_only_by_cause": dict(Counter(cat(k, 0) for k in mine - ref)),
       "compounds_with_salt": sum("." in s for s in sub.drop_duplicates("compound_id").smiles),
       "compounds_total": int(sub.compound_id.nunique())}
ref_ns = {k for k in ref if not (salt(k[1]) or salt(k[2]))}
mine_ns = {k for k in mine if not (salt(k[1]) or salt(k[2]))}
res["excluding_salts"] = {"mmpdb": len(ref_ns), "mine": len(mine_ns), "both": len(ref_ns & mine_ns),
                          "recall": len(ref_ns & mine_ns) / len(ref_ns), "precision": len(ref_ns & mine_ns) / len(mine_ns)}
oth = sorted(k for k in ref - mine if cat(k, 0) == "other")[:3]
res["other_examples"] = [{"key": list(k), "a": smi[k[1]], "b": smi[k[2]]} for k in oth]
(ROOT / "validation" / "partB_disagreements.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
