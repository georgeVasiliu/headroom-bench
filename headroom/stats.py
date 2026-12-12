"""The tests the pre-registration uses. Standard library only, exact where
feasible, deterministic everywhere."""
import math
import random

EXACT_MAX_PAIRS = 20


def sign_flip_p(diffs, seed=0, draws=200000):
    """One-sided paired sign-flip (randomisation) test.

    H0: each difference is as likely to have either sign. The p-value is the
    share of sign assignments whose sum is at least the observed sum. Exact
    by enumeration up to EXACT_MAX_PAIRS non-zero differences; above that, a
    seeded Monte Carlo estimate with the +1 correction, which never
    understates p. Zero differences carry no information and are dropped.
    """
    d = [float(x) for x in diffs if x != 0]
    if any(x != x or x in (float("inf"), float("-inf")) for x in d):
        raise ValueError("differences must be finite")
    if not d:
        return 1.0
    observed = sum(d)
    mags = [abs(x) for x in d]
    tol = 1e-9 * max(1.0, sum(mags))
    if len(d) <= EXACT_MAX_PAIRS:
        sums = [0.0]
        for m in mags:                       # every sign assignment's sum, built by doubling
            sums = [x + m for x in sums] + [x - m for x in sums]
        return sum(1 for x in sums if x >= observed - tol) / len(sums)
    rng = random.Random(seed)
    hits = sum(1 for _ in range(draws)
               if sum(m if rng.random() < 0.5 else -m for m in mags) >= observed - tol)
    return (hits + 1) / (draws + 1)


def holm(pvalues):
    """Holm's step-down adjustment. Takes {name: p}; returns {name: adjusted
    p}. Rejecting where adjusted p <= alpha controls the family-wise error
    rate at alpha under any dependence."""
    for p in pvalues.values():
        if not 0.0 <= p <= 1.0:
            raise ValueError("p-values must lie in [0, 1]")
    order = sorted(pvalues, key=lambda k: (pvalues[k], k))
    m = len(order)
    out, running = {}, 0.0
    for i, name in enumerate(order):
        running = max(running, min(1.0, (m - i) * pvalues[name]))
        out[name] = running
    return out


def split_alpha(alpha, looks):
    """The significance level to use at each of `looks` planned analyses so
    that the chance of any false positive over all of them stays at most
    alpha (Bonferroni over looks: simple, valid, slightly conservative)."""
    if looks < 1 or not 0 < alpha < 1:
        raise ValueError("need looks >= 1 and 0 < alpha < 1")
    return alpha / looks


def sign_test_p(diffs):
    """One-sided exact sign test. H0: a non-zero difference is as likely
    negative as positive. p = P(at least this many positives among the
    non-zero differences). Zeros are dropped. Only signs are used, so no
    task's scale or noise can dominate."""
    d = [x for x in diffs if x != 0]
    if any(x != x for x in d):
        raise ValueError("differences must be numbers")
    n, wins = len(d), sum(1 for x in d if x > 0)
    return sum(math.comb(n, k) for k in range(wins, n + 1)) / 2 ** n
