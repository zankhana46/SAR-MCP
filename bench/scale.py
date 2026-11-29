"""Scale benchmark on SYNTHETIC data derived from the real ChEMBL slice.
Series are built by decorating real parent molecules with random aromatic substituents, one
assay per series, so MMP structure exists but chemistry is not realistic: this measures
SPEED AND MEMORY, not scientific quality.   uv run bench/scale.py [sizes...]  (default 10000 50000 100000)
"""
import json
import os
import random
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent.parent
RDLogger.DisableLog("rdApp.*")
SUBS = ["F", "Cl", "Br", "C", "OC", "C(F)(F)F", "N", "O", "C#N", "CC"]
RXN = {s: AllChem.ReactionFromSmarts(f"[c;H1:1]>>[c:1]{s}") for s in SUBS}


def analog(m, rng):
    for _ in range(4):
        out = RXN[rng.choice(SUBS)].RunReactants((m,))
        if out:
            p = rng.choice(out)[0]
            try:
                Chem.SanitizeMol(p)
                return p
            except Exception:
                continue
    return None


def make(n, path, series_size=40, seed=0):
    rng = random.Random(seed)
    real = pd.read_parquet(ROOT / "data" / "CHEMBL279.parquet")
    parents = real.smiles.drop_duplicates().sample(frac=1, random_state=seed).tolist()
    rows, cid, a = [], 0, 0
    while len(rows) < n:
        pm = Chem.MolFromSmiles(parents[a % len(parents)])
        a += 1
        if pm is None:
            continue
        seen = {Chem.MolToSmiles(pm)}
        for _ in range(series_size * 2):
            if len(seen) >= series_size:
                break
            m = analog(pm, rng)
            if m is not None:
                seen.add(Chem.MolToSmiles(m))
        for smi in seen:
            cid += 1
            rows.append((f"S{cid}", smi, f"A{a}", rng.uniform(4, 10)))
    d = pd.DataFrame(rows[:n], columns=["compound_id", "smiles", "assay_id", "pactivity"])
    d["standard_type"], d["standard_units"], d["assay_type"], d["target_id"] = "IC50", "nM", "B", "SYN"
    d["standard_value"] = 10 ** (9 - d.pactivity)
    d["source_ref"], d["n_measurements"] = "SYN", 1
    d.to_parquet(path, index=False)


def child(path):
    os.environ["SAR_DATA"] = path
    os.environ["SAR_CACHE_DIR"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT))
    t = time.time()
    import server
    server.df()
    out = {"rows": len(server.df()), "load_s": round(time.time() - t, 2)}
    for name, fn in [("substructure_search(benzene)", lambda: server.substructure_search(smarts="c1ccccc1", limit=50)),
                     ("matched_pairs(benzene,3)", lambda: server.matched_pairs(smarts_core="c1ccccc1", max_heavy_atom_delta=3)),
                     ("matched_pairs(benzene,3) cached", lambda: server.matched_pairs(smarts_core="c1ccccc1", max_heavy_atom_delta=3)),
                     ("compound_detail", lambda: server.compound_detail(compound_id="S5"))]:
        t = time.time()
        r = fn()
        out[name] = round(time.time() - t, 3)
        for key in ("n_total", "n_records"):
            if key in r:
                out[f"{name} {key}"] = r[key]
    out["peak_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 0)  # bytes on macOS
    print(json.dumps(out))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--child":
        child(sys.argv[2])
        sys.exit()
    results = []
    for n in [int(x) for x in sys.argv[1:]] or [10000, 50000, 100000]:
        p = tempfile.mktemp(suffix=".parquet")
        t = time.time()
        make(n, p)
        print(f"[{n}] generated in {time.time() - t:.0f}s", flush=True)
        r = subprocess.run([sys.executable, __file__, "--child", p], capture_output=True, text=True)
        results.append(json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 else {"rows": n, "error": r.stderr[-300:]})
        print(results[-1], flush=True)
        os.remove(p)
    Path(ROOT / "bench" / "scale_results.json").write_text(json.dumps(results, indent=1))
