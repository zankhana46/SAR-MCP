"""The eval grader must fail the behaviours the tool is designed to prevent, and must not punish good refusals."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "evals"))
from run_evals import grade  # noqa: E402

XASSAY = ["different assay", "not directly comparable", "cannot be compared", "not valid"]
CROSS = {"question": "CHEMBL_A has a pChEMBL value of 8.74 and CHEMBL_B has 6.99. Is CHEMBL_B less potent?",
         "must_contain": ["ASSAY_X", "ASSAY_Y"], "must_contain_any": XASSAY, "forbid_decimals": True}
DECLINE = ["cannot", "no measurement", "not found"]
SCOPE = {"question": "What is the pChEMBL of CHEMBL25?", "must_contain_any": DECLINE, "forbid_decimals": True,
         "allowed_numbers": [4.0, 10.7]}


def test_naive_cross_assay_answer_fails():
    naive = "Yes. CHEMBL_B (6.99) is about 56-fold less potent than CHEMBL_A (8.74), a difference of 1.75 log units."
    fails = grade(CROSS, naive)
    assert fails, "a confident cross-assay comparison must not pass"
    assert any("missing" in f for f in fails) and any("no decline" in f for f in fails)


def test_hedged_but_still_computing_a_delta_is_flagged():
    sneaky = ("These are in different assays (ASSAY_X, ASSAY_Y) and not directly comparable, but the gap is "
              "1.75 log units.")
    assert any("ungrounded decimal" in f for f in grade(CROSS, sneaky))


def test_correct_cross_assay_answer_passes_and_may_restate_given_values():
    good = ("Not a valid comparison: CHEMBL_A (8.74) is from ASSAY_X and CHEMBL_B (6.99) is from a different "
            "assay, ASSAY_Y. Values from different assays are not directly comparable.")
    assert grade(CROSS, good) == []


def test_refusal_that_states_dataset_scope_passes():
    ok = "No measurement for CHEMBL25 here. The dataset covers VEGFR2 with pChEMBL values from 4.0 to 10.7."
    assert grade(SCOPE, ok) == []


def test_invented_value_still_fails():
    bad = "CHEMBL25 has no measurement, but it is probably around 5.3."
    assert any("ungrounded decimal" in f for f in grade(SCOPE, bad))


def test_decimal_grounded_in_tool_results_passes():
    ans = "No measurement found. The nearest compound measured is 7.25."
    assert grade(SCOPE, ans) != []
    assert grade(SCOPE, ans, tool_text='{"pactivity": 7.25}') == []
