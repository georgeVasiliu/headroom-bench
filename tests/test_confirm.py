"""The registered analysis on made-up tables: it must not find an effect
that is not there, and must not be fooled by missing or void runs."""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "analysis"))
from confirm import above_best_known, analyse  # noqa: E402

REF = {"a": {"baseline": 0.0, "best_known": 100.0}, "b": {"baseline": 1000.0, "best_known": 2000.0}}


def table(score, arms=("P", "X", "Y"), reps=10):
    return [{"task": t, "arm": a, "rep": r, "status": "finished", "best_score": str(score(t, a, r))}
            for t in REF for a in arms for r in range(reps)]


def base(t):
    return REF[t]["baseline"]


def test_identical_arms_tie_everywhere():
    res = analyse(table(lambda t, a, r: base(t) + 10 * r), REF)
    assert all(v["ties"] == v["pairs"] == 20 and v["p"] == 1.0 and not v["beats_plain"] for v in res.values())


def test_a_real_effect_is_found_and_a_harmful_arm_is_not_called_better():
    res = analyse(table(lambda t, a, r: base(t) + 10 * r + {"P": 0, "X": 1, "Y": -1}[a]), REF)
    assert res["X"]["wins"] == 20 and res["X"]["beats_plain"] and res["X"]["p"] == 2.0 ** -20
    assert res["Y"]["losses"] == 20 and res["Y"]["p"] == 1.0 and not res["Y"]["beats_plain"]
    assert res["Y"]["mean_d"] < 0 < res["X"]["mean_d"]


def test_one_huge_win_does_not_carry_the_test():
    """Signs, not sizes: one giant improvement among small losses is a loss."""
    def score(t, a, r):
        if a == "P":
            return base(t) + 50
        return base(t) + (99 if r == 0 else 49)
    res = analyse(table(score, arms=("P", "X")), REF)
    assert res["X"]["wins"] == 2 and res["X"]["losses"] == 18 and not res["X"]["beats_plain"]


def test_pairs_are_within_task_and_repetition_not_pooled():
    """X is better in every pair, yet plain's run-to-run swing dwarfs the gain."""
    res = analyse(table(lambda t, a, r: base(t) + 9 * r + (0.5 if a == "X" else 0), arms=("P", "X")), REF)
    assert res["X"]["wins"] == 20 and res["X"]["beats_plain"]


def test_void_and_pending_runs_drop_their_pair_only():
    rows = table(lambda t, a, r: base(t) + (1 if a == "X" else 0), arms=("P", "X"))
    rows[0]["status"] = "void"                      # a plain run: its pair goes for every arm
    rows[-1]["status"] = "pending"; rows[-1]["best_score"] = ""
    res = analyse(rows, REF)
    assert res["X"]["pairs"] == 18 and res["X"]["wins"] == 18


def test_holm_is_applied_across_arms():
    """Seven arms each with p just under 0.05 alone: none survives."""
    arms = ("P",) + tuple("ABCDEFG")
    def score(t, a, r):
        return base(t) + (0 if a == "P" else (-1 if (t, r) == ("a", 0) else (1 if r < 5 else 0)))   # 9 wins, 1 loss, 10 ties
    res = analyse(table(score, arms=arms), REF)
    assert all(v["p"] == 11 / 1024 < 0.05 and not v["beats_plain"] and v["p_holm"] == 77 / 1024 for v in res.values())


def test_false_positive_rate_under_no_effect():
    rng, hits, trials = random.Random(3), 0, 300
    for _ in range(trials):
        res = analyse(table(lambda t, a, r: base(t) + rng.random() * 100, arms=("P",) + tuple("ABCDEFG"), reps=6), REF)
        hits += any(v["beats_plain"] for v in res.values())
    assert hits / trials <= 0.05 + 0.03


def test_many_small_wins_with_a_few_collapses_is_not_better():
    """Wins 17 of 20 pairs by a hair, loses 3 by everything: mean d < 0."""
    def score(t, a, r):
        if a == "P":
            return base(t) + 50
        return base(t) + (0 if r == 0 or (t, r) == ("a", 1) else 51)
    res = analyse(table(score, arms=("P", "X")), REF)
    assert res["X"]["wins"] == 17 and res["X"]["p_holm"] <= 0.05 and res["X"]["mean_d"] < 0
    assert not res["X"]["beats_plain"]


def test_scores_above_best_known_are_listed_not_dropped():
    rows = table(lambda t, a, r: REF[t]["best_known"] + (1 if (t, a, r) == ("b", "X", 3) else 0), arms=("P", "X"))
    rows[0]["best_score"] = ""
    flagged = above_best_known(rows, REF)
    assert [(r["task"], r["arm"], r["rep"]) for r in flagged] == [("b", "X", 3)]
    assert analyse(rows, REF)["X"]["wins"] == 1
