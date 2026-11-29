"""Matched molecular pair engine (single acyclic-bond cut, same-assay only). Kept separate from
server.py so worker processes can import it without the MCP stack."""
import os
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
PARALLEL_THRESHOLD = 3000      # unique core-containing molecules; below this serial is faster
WORKERS = int(os.environ.get("SAR_WORKERS", os.cpu_count() or 1))


def splits_reference(m, core):
    """Slow reference implementation (kept for tests): cut each acyclic single bond, re-match the
    core on the fragments. Yields (context_smiles, variable_smiles, n_variable_heavy)."""
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        fm = Chem.FragmentOnBonds(m, [b.GetIdx()], addDummies=True, dummyLabels=[(0, 0)])
        frags = Chem.GetMolFrags(fm, asMols=True)
        if len(frags) != 2:
            continue
        for ctx, var in (frags, frags[::-1]):
            if ctx.HasSubstructMatch(core):
                n_var = sum(1 for a in var.GetAtoms() if a.GetAtomicNum() > 0)
                yield Chem.MolToSmiles(ctx), Chem.MolToSmiles(var), n_var


def _side(adj, start, blocked):
    """Atoms reachable from `start` without crossing the bond `blocked` = (i, j)."""
    seen, stack = {start}, [start]
    while stack:
        a = stack.pop()
        for n in adj[a]:
            if n not in seen and {a, n} != set(blocked):
                seen.add(n)
                stack.append(n)
    return seen


def splits(m, core, max_var=None):
    """Same output as splits_reference but only fragments valid cuts: a cut is valid when some
    core match lies entirely on one side (that side is the context, the other the variable)."""
    matches = [frozenset(x) for x in m.GetSubstructMatches(core, uniquify=True, maxMatches=1000)]
    if not matches or len(Chem.GetMolFrags(m)) != 1:   # multi-fragment (salt) entries: reference skips them too
        return
    adj = [[n.GetIdx() for n in a.GetNeighbors()] for a in m.GetAtoms()]
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        side_i = _side(adj, i, (i, j))
        side_j = set(range(m.GetNumAtoms())) - side_i
        valid = [(side_i, side_j) for mt in matches if mt <= side_i][:1] + \
                [(side_j, side_i) for mt in matches if mt <= side_j][:1]
        if max_var is not None:
            valid = [(c, v) for c, v in valid if len(v) <= max_var]
        if not valid:
            continue
        fm = Chem.FragmentOnBonds(m, [b.GetIdx()], addDummies=True, dummyLabels=[(0, 0)])
        f1, f2 = Chem.GetMolFrags(fm, asMols=True)
        # GetMolFrags orders fragments by lowest atom index, so f1 is the side containing atom 0
        smi = {True: Chem.MolToSmiles(f1), False: Chem.MolToSmiles(f2)}
        for ctx_atoms, var_atoms in valid:
            has0 = 0 in ctx_atoms
            yield smi[has0], smi[not has0], len(var_atoms)


def _chunk_job(args):
    smarts, smiles_list = args
    core = Chem.MolFromSmarts(smarts)
    return [(s, list(splits(Chem.MolFromSmiles(s), core))) for s in smiles_list]


def all_splits(smarts: str, smiles: list) -> dict:
    """{smiles: [(context, variable, n_variable_heavy), ...]} for unique molecules, parallel when large."""
    if len(smiles) < PARALLEL_THRESHOLD or WORKERS < 2:
        return dict(_chunk_job((smarts, smiles)))
    size = max(200, len(smiles) // (WORKERS * 4))
    chunks = [(smarts, smiles[i:i + size]) for i in range(0, len(smiles), size)]
    with ProcessPoolExecutor(WORKERS, mp_context=mp.get_context("spawn")) as ex:
        return {s: sp for part in ex.map(_chunk_job, chunks) for s, sp in part}


def find_pairs(d: pd.DataFrame, smarts: str, max_heavy_atom_delta: int, mol_fn=Chem.MolFromSmiles) -> list:
    """All same-assay single-cut matched pairs (uncapped, deterministic order)."""
    core = Chem.MolFromSmarts(smarts)
    core_hits = [s for s in d.smiles.unique() if (m := mol_fn(s)) and m.HasSubstructMatch(core)]
    table = all_splits(smarts, core_hits)
    sub = d[d.smiles.isin(set(core_hits))]
    groups: dict = {}  # (assay_id, context) -> {compound_id: (row, variable, n_variable)}
    for r in sub.itertuples():
        for ctx, var, n in table[r.smiles]:
            groups.setdefault((r.assay_id, ctx), {})[r.compound_id] = (r, var, n)
    best: dict = {}  # (assay, a_id, b_id) -> pair with smallest heavy-atom delta
    for (assay, ctx), members in groups.items():
        items = sorted(((n, cid, r, var) for cid, (r, var, n) in members.items()), key=lambda t: (t[0], t[1]))
        for i, (na, ia, ra, va) in enumerate(items):
            for nb, ib, rb, vb in items[i + 1:]:
                if nb - na > max_heavy_atom_delta:
                    break  # sorted by size: no later member can be within the window
                if va == vb:
                    continue
                (x, rx, vx), (y, ry, vy) = sorted([(ia, ra, va), (ib, rb, vb)], key=lambda t: t[0])
                key = (assay, x, y)
                if key in best and best[key]["heavy_atom_delta"] <= nb - na:
                    continue
                best[key] = {
                    "assay_id": assay, "standard_type": rx.standard_type,
                    "a": {"compound_id": x, "smiles": rx.smiles, "pactivity": round(float(rx.pactivity), 3)},
                    "b": {"compound_id": y, "smiles": ry.smiles, "pactivity": round(float(ry.pactivity), 3)},
                    "transformation": f"{vx}>>{vy}", "context": ctx,
                    "delta_pactivity": round(float(ry.pactivity - rx.pactivity), 3),
                    "heavy_atom_delta": nb - na,
                }
    return sorted(best.values(), key=lambda p: (-abs(p["delta_pactivity"]), p["assay_id"], p["a"]["compound_id"], p["b"]["compound_id"]))  # deterministic ties


