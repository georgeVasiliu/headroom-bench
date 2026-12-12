"""The registered analysis (PREREG.md). Standard library only.

    python3 -m headroom.experiment collect PHASE ROOT > results.csv
    python3 analysis/confirm.py results.csv
"""
import csv
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from headroom.stats import holm, sign_test_p  # noqa: E402

ALPHA, CONTROL = 0.05, "P"


def analyse(rows, ref):
    """rows: dicts with task, arm, rep, status, best_score. ref: {task:
    {baseline, best_known}}. One pair per (task, rep): arm minus plain, in
    normalised score. A pair with either run missing is left out."""
    n = {}
    for r in rows:
        if r["status"] in ("pending", "void") or r["best_score"] in ("", None):
            continue
        b, top = ref[r["task"]]["baseline"], ref[r["task"]]["best_known"]
        n[(r["arm"], r["task"], str(r["rep"]))] = (float(r["best_score"]) - b) / (top - b)
    out = {}
    for arm in sorted({a for a, _, _ in n} - {CONTROL}):
        d = [n[(arm, t, rep)] - n[(CONTROL, t, rep)] for a, t, rep in sorted(n)
             if a == arm and (CONTROL, t, rep) in n]
        out[arm] = {"pairs": len(d), "wins": sum(x > 0 for x in d), "losses": sum(x < 0 for x in d),
                    "ties": sum(x == 0 for x in d), "mean_d": sum(d) / len(d) if d else 0.0, "p": sign_test_p(d)}
    for arm, adj in holm({a: v["p"] for a, v in out.items()}).items():
        out[arm]["p_holm"] = adj
        out[arm]["beats_plain"] = adj <= ALPHA and out[arm]["mean_d"] > 0
    return out


def above_best_known(rows, ref):
    """Runs scoring above the best known solution: to be inspected by hand
    (a better construction, or a hole in the verifier)."""
    return [r for r in rows if r.get("best_score") not in ("", None)
            and float(r["best_score"]) > ref[r["task"]]["best_known"]]


def main(argv):
    ref = json.load(open(os.path.join(REPO, "tasks", "reference.json")))
    rows = list(csv.DictReader(open(argv[1])))
    res = analyse(rows, ref)
    print("arm, pairs, wins, losses, ties, mean d, p, Holm p, beats plain")
    for arm, v in res.items():
        print("%s, %d, %d, %d, %d, %+.3f, %.4f, %.4f, %s" % (
            arm, v["pairs"], v["wins"], v["losses"], v["ties"], v["mean_d"], v["p"], v["p_holm"],
            "yes" if v["beats_plain"] else "no"))
    for r in above_best_known(rows, ref):
        print("above best known: %s %s arm %s score %s" % (r["run"], r["task"], r["arm"], r["best_score"]))


if __name__ == "__main__":
    main(sys.argv)
