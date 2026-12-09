"""Power of the planned test, simulated from plain-arm pilot runs.

    python3 analysis/power.py RESULTS.csv [--signs] [--jump] [task ...]

Model, stated so it can be attacked:
- A run's outcome is n = (best_score - baseline) / (best_known - baseline).
- A comparator run on a task is drawn, with replacement, from that task's
  pilot runs. Nothing is assumed about the shape (several tasks are bimodal).
- A treated run is another such draw, improved in one of two ways with the
  same mean gain f * (1 - n):
    shift (default): every run moves a fraction f of the way to n = 1;
    --jump: a fraction f of runs reach n = 1, the rest are unchanged.
  Real effects are probably nearer --jump (a method changes which
  construction is found, in some runs). Runs at n >= 1 are never changed.
- One pair per (task, repetition): d = treated - comparator. Test: one-sided
  paired sign-flip on the sum of d, or with --signs on the sum of sign(d)
  (the sign test), which no single noisy task can dominate.
- m hypotheses and L equally spaced looks are paid for by testing each at
  0.05 / (m * L) (Bonferroni; Holm and the registered rule can only reject more).
Needs numpy. The registered analysis itself uses headroom/stats.py.
"""
import csv
import json
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALPHA, SIMS, FLIPS = 0.05, 2000, 20000


def pilot(path, tasks=None):
    ref = json.load(open(os.path.join(REPO, "tasks", "reference.json")))
    out = {}
    for r in csv.DictReader(open(path)):
        if r["arm"] != "P" or r["status"] in ("pending", "void") or (tasks and r["task"] not in tasks):
            continue
        b, top = ref[r["task"]]["baseline"], ref[r["task"]]["best_known"]
        score = r.get("best_score") or r["score"] or b
        out.setdefault(r["task"], []).append((float(score) - b) / (top - b))
    return {t: np.array(v) for t, v in sorted(out.items())}


def p_values(d, rng):
    """One-sided sign-flip p for each row of d (Monte Carlo, +1 corrected)."""
    signs = rng.choice((-1.0, 1.0), size=(FLIPS, d.shape[1]))
    null = np.abs(d) @ signs.T                                   # sims x flips
    obs = d.sum(axis=1, keepdims=True)
    return ((null >= obs - 1e-12).sum(axis=1) + 1) / (FLIPS + 1)


def power(values, reps, f, m, looks, rng, signs_only=False, jump=False):
    """Chance of rejecting at any look. f = 0 gives the false-positive rate."""
    blocks = []
    for v in values.values():
        comp = rng.choice(v, size=(SIMS, reps))
        arm = rng.choice(v, size=(SIMS, reps))
        gain = (rng.random(arm.shape) < f) if jump else f
        blocks.append(np.where(arm < 1, arm + gain * (1 - arm), arm) - comp)
    d = np.stack(blocks, axis=2)                                 # sims x reps x tasks
    if signs_only:                                               # sign test: scale-free across tasks
        d = np.sign(d)
    hit = np.zeros(SIMS, bool)
    for k in range(1, looks + 1):
        upto = round(reps * k / looks)
        hit |= p_values(d[:, :upto, :].reshape(SIMS, -1), rng) <= ALPHA / (m * looks)
    return hit.mean()


def main(argv):
    signs_only, jump = "--signs" in argv, "--jump" in argv
    argv = [a for a in argv if a not in ("--signs", "--jump")]
    values = pilot(argv[1], set(argv[2:]))
    print("statistic: %s; effect: %s" % ("sum of signs of d" if signs_only else "sum of d", "jump" if jump else "shift"))
    print("task, pilot runs, mean n, sd n")
    for t, v in values.items():
        print("%s, %d, %.3f, %.3f" % (t, len(v), v.mean(), v.std(ddof=1)))
    rng = np.random.default_rng(20261209)
    fs = (0.0, 0.1, 0.2, 0.3, 0.5)
    print("\nreps per cell, pairs, hypotheses, looks, " + ", ".join("f=%.1f" % f for f in fs))
    for m in (1, 2, 4, 8):
        for looks in (1, 2):
            for reps in (4, 6, 8, 12, 16):
                row = [power(values, reps, f, m, looks, rng, signs_only, jump) for f in fs]
                print("%d, %d, %d, %d, " % (reps, reps * len(values), m, looks) + ", ".join("%.2f" % x for x in row))


if __name__ == "__main__":
    main(sys.argv)
