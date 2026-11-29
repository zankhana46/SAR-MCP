"""Part B: recall/precision of server.find_pairs vs mmpdb (single cut) on the 15 largest assays.
Needs mmpdb in a scratch venv: pass its bin dir as argv[1]. Writes validation/partB.json."""
import json
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
RDLogger.DisableLog("rdApp.*")
from mmp import find_pairs  # noqa: E402

MMPDB = Path(sys.argv[1]) / "mmpdb"
DF = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
top = DF.assay_id.value_counts().head(15).index
sub = DF[DF.assay_id.isin(top)].reset_index(drop=True)
assert sub.smiles.nunique() == sub.compound_id.nunique(), "smiles<->id not 1:1 in subset"
print("subset:", len(sub), "rows", sub.compound_id.nunique(), "compounds", sub.assay_id.nunique(), "assays")

tmp = Path(tempfile.mkdtemp(prefix="mmp_"))
smi = tmp / "in.smi"
sub.drop_duplicates("compound_id")[["smiles", "compound_id"]].to_csv(smi, sep=" ", header=False, index=False)
run = lambda *a: subprocess.run([str(MMPDB), *a], check=True, capture_output=True, text=True)  # noqa: E731
run("fragment", str(smi), "--num-cuts", "1", "--cut-smarts", "[*]!@!=!#[*]", "--max-rotatable-bonds", "1000",
    "--max-heavies", "1000", "--min-heavies-per-const-frag", "0", "--min-heavies-total-const-frag", "0",
    "-o", str(tmp / "f.fragdb"))
run("index", str(tmp / "f.fragdb"), "-o", str(tmp / "i.mmpdb"), "--max-variable-heavies", "1000",
    "--max-variable-ratio", "1.0", "--min-variable-heavies", "0", "--max-heavies-transf", "3",
    "--max-frac-trans", "1.0", "--min-radius", "0", "--max-radius", "0")
con = sqlite3.connect(tmp / "i.mmpdb")
rows = con.execute("""SELECT c1.public_id, c2.public_id, s1.num_heavies, s2.num_heavies, s1.smiles, s2.smiles, p.constant_id
  FROM pair p JOIN compound c1 ON c1.id=p.compound1_id JOIN compound c2 ON c2.id=p.compound2_id
  JOIN rule_environment re ON re.id=p.rule_environment_id JOIN rule r ON r.id=re.rule_id
  JOIN rule_smiles s1 ON s1.id=r.from_smiles_id JOIN rule_smiles s2 ON s2.id=r.to_smiles_id""").fetchall()
assays = sub.groupby("compound_id").assay_id.apply(set).to_dict()
ref = {}
for a, b, na, nb, sa, sb, cid in rows:
    if abs(na - nb) > 3:
        continue
    for assay in assays[a] & assays[b]:
        ref.setdefault((assay, *sorted((a, b))), (sa, sb, cid))
mine_list = find_pairs(sub, "*", 3)
mine = {(p["assay_id"], p["a"]["compound_id"], p["b"]["compound_id"]): p for p in mine_list}
both = set(ref) & set(mine)
res = {"subset_rows": len(sub), "subset_compounds": int(sub.compound_id.nunique()), "assays": len(top),
       "mmpdb_pairs": len(ref), "mine_pairs": len(mine), "intersection": len(both),
       "recall_vs_mmpdb": len(both) / len(ref), "precision_vs_mmpdb": len(both) / len(mine),
       "mmpdb_only": len(set(ref) - set(mine)), "mine_only": len(set(mine) - set(ref))}
ex = lambda keys, d: [{"key": list(k), "detail": d[k] if k in d else None} for k in sorted(keys)[:6]]  # noqa: E731
res["examples_mmpdb_only"] = ex(set(ref) - set(mine), {k: [str(v[0]), str(v[1])] for k, v in ref.items()})
res["examples_mine_only"] = ex(set(mine) - set(ref), {k: [p["transformation"], p["context"]] for k, p in mine.items()})
(ROOT / "validation" / "partB.json").write_text(json.dumps(res, indent=1))
print(json.dumps({k: v for k, v in res.items() if not k.startswith("examples")}, indent=1))
