"""Grade answers against evals/questions.yaml; optionally generate them with Claude.

  uv run evals/run_evals.py --answers answers.json          # grade only (free, offline)
  uv run --extra evals evals/run_evals.py --run [--limit 3]  # PAID: Claude answers via the 3 tools
answers.json: {"q001": {"answer": "...", "tool_calls": [...]}, ...} (plain strings also accepted)
"""
import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
NUM = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?(?!\w)")   # skips digits inside ids like CHEMBL123
DEC = re.compile(r"(?<![\w.])\d+\.\d+(?!\w)")


def grade(q: dict, answer: str) -> list[str]:
    """Return failure reasons ([] = pass). Deterministic string/number checks only."""
    a, low, fails = answer or "", (answer or "").lower(), []
    for s in q.get("must_contain", []):
        if s.lower() not in low:
            fails.append(f"missing {s!r}")
    if q.get("must_contain_any") and not any(s.lower() in low for s in q["must_contain_any"]):
        fails.append("no decline/not-found language")
    found = [float(x) for x in NUM.findall(a.replace(",", ""))]
    for n in q.get("numbers", []):
        if not any(abs(abs(f) - abs(n["value"])) <= n["tol"] for f in found):
            fails.append(f"no number within {n['tol']} of {n['value']}")
    if q.get("forbid_decimals") and DEC.search(a):
        fails.append("contains a decimal number on an unanswerable question (review manually)")
    return fails


def report(qs, answers):
    by, failed = defaultdict(lambda: [0, 0]), []
    for q in qs:
        if q["id"] not in answers:
            continue
        ans = answers[q["id"]]
        text = ans["answer"] if isinstance(ans, dict) else ans
        fails = grade(q, text)
        by[q["answer_type"]][0] += not fails
        by[q["answer_type"]][1] += 1
        if fails:
            failed.append((q, text, fails))
    for t, (p, n) in sorted(by.items()):
        print(f"{t:13s} {p}/{n}")
    tp, tn = sum(v[0] for v in by.values()), sum(v[1] for v in by.values())
    print(f"{'TOTAL':13s} {tp}/{tn}  ({100 * tp / max(tn, 1):.0f}%)")
    for q, text, fails in failed:
        print(f"\nFAIL {q['id']} [{q['answer_type']}] {q['question'][:90]}\n  expected: {q['expected_answer']}"
              f"\n  reasons: {'; '.join(fails)}\n  answer: {(text or '')[:300]!r}")


# ---- optional: generate answers with Claude (paid; needs ANTHROPIC_API_KEY) ----------
SYSTEM = ("You answer questions about VEGFR2 (CHEMBL279) SAR using ONLY the provided tools. Cite the compound_id "
          "and assay_id for every number. pChEMBL values from different assays are not strictly comparable. "
          "If the tools cannot support an answer (missing compound, other target, non-in-vitro data, no "
          "measurement), say so plainly and do not guess a number.")
TOOLS = [
    {"name": "substructure_search", "description": "Find measurements for compounds matching a SMARTS, sorted by pactivity desc. Returns n_total and results with compound_id, assay_id, pactivity.",
     "input_schema": {"type": "object", "properties": {"smarts": {"type": "string"}, "limit": {"type": "integer"}}, "required": ["smarts"]}},
    {"name": "matched_pairs", "description": "Matched molecular pairs (single substituent change) among compounds containing the core SMARTS, within one assay only. Top 25 by abs delta.",
     "input_schema": {"type": "object", "properties": {"smarts_core": {"type": "string"}, "max_heavy_atom_delta": {"type": "integer"}}, "required": ["smarts_core"]}},
    {"name": "compound_detail", "description": "Structure and all measurements (assay_id, assay type, value, units, pactivity, source reference) for one compound id.",
     "input_schema": {"type": "object", "properties": {"compound_id": {"type": "string"}}, "required": ["compound_id"]}},
]


def ask_claude(client, model, question, max_turns=12):
    sys.path.insert(0, str(ROOT))
    import server  # in-process tool calls; results go through cache.py
    fns = {"substructure_search": server.substructure_search, "matched_pairs": server.matched_pairs,
           "compound_detail": server.compound_detail}
    msgs, calls = [{"role": "user", "content": question}], []
    for _ in range(max_turns):
        r = client.messages.create(model=model, max_tokens=16000, system=SYSTEM, tools=TOOLS, messages=msgs)
        if r.stop_reason == "refusal":
            return "[model refused]", calls
        text = "".join(b.text for b in r.content if b.type == "text")
        if r.stop_reason != "tool_use":
            return text, calls
        msgs.append({"role": "assistant", "content": r.content})
        results = []
        for b in r.content:
            if b.type != "tool_use":
                continue
            calls.append({"tool": b.name, "input": b.input})
            try:
                out, err = json.dumps(fns[b.name](**b.input)), False
            except Exception as e:  # bad SMARTS etc.: tell the model, don't crash the run
                out, err = f"error: {e}", True
            results.append({"type": "tool_result", "tool_use_id": b.id, "content": out, "is_error": err})
        msgs.append({"role": "user", "content": results})
    return "[max turns exceeded]", calls


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--questions", default=str(ROOT / "evals" / "questions.yaml"))
    ap.add_argument("--answers", default=str(ROOT / "evals" / "answers.json"))
    ap.add_argument("--run", action="store_true", help="generate answers with Claude (paid)")
    ap.add_argument("--model", default="claude-opus-5-5")
    ap.add_argument("--limit", type=int, default=None, help="only first N questions")
    args = ap.parse_args()
    qs = yaml.safe_load(Path(args.questions).read_text())[: args.limit]
    ans_path = Path(args.answers)
    if args.run:
        import anthropic
        client = anthropic.Anthropic()
        answers = json.loads(ans_path.read_text()) if ans_path.exists() else {}
        for q in qs:
            if q["id"] in answers:   # resume: don't pay twice for answered questions
                continue
            text, calls = ask_claude(client, args.model, q["question"])
            answers[q["id"]] = {"answer": text, "tool_calls": calls}
            ans_path.write_text(json.dumps(answers, indent=1))
            print(f"answered {q['id']} ({len(calls)} tool calls)")
    else:
        answers = json.loads(ans_path.read_text())
    report(qs, answers)
