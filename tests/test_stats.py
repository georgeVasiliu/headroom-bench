"""The statistics, checked against brute force and against their own
guarantees rather than against themselves."""
import itertools
import random

import pytest

from headroom.stats import EXACT_MAX_PAIRS, holm, sign_flip_p, split_alpha


def brute(diffs):
    d = [x for x in diffs if x != 0]
    obs = sum(d)
    n = 0
    for mask in range(2 ** len(d)):
        s = sum(abs(x) if mask >> i & 1 else -abs(x) for i, x in enumerate(d))
        n += s >= obs - 1e-12
    return n / 2 ** len(d)


def test_known_values():
    assert sign_flip_p([1] * 12) == 1 / 4096
    assert sign_flip_p([-1] * 12) == 1.0
    assert sign_flip_p([]) == 1.0 and sign_flip_p([0, 0, 0]) == 1.0
    assert sign_flip_p([3]) == 0.5 and sign_flip_p([-3]) == 1.0
    assert sign_flip_p([1, 2, 3]) == 1 / 8
    assert sign_flip_p([1, 2, -3]) == 5 / 8      # sums >= 0: +++, ++-, +-+, -++, --+


def test_matches_independent_brute_force():
    rng = random.Random(1)
    for _ in range(200):
        d = [rng.choice([-3, -2, -1, 0, 1, 2, 3, 0.5, -0.5, 7]) for _ in range(rng.randint(1, 10))]
        assert sign_flip_p(d) == pytest.approx(brute(d), abs=1e-12), d


def test_ties_and_zeros():
    assert sign_flip_p([1, 1, 0, 0, 0]) == sign_flip_p([1, 1])
    assert sign_flip_p([1, -1]) == 3 / 4          # sums 2, 0, 0, -2: three are >= 0
    assert sign_flip_p([0.1 + 0.2, -0.3]) == 3 / 4   # floating-point near-ties count as ties


def test_scale_and_order_invariance():
    d = [5, -2, 3, 1, -1, 4, 0.5]
    assert sign_flip_p(d) == sign_flip_p([x * 1e6 for x in d]) == sign_flip_p([x * 1e-6 for x in d]) == sign_flip_p(d[::-1])


def test_type_one_error_is_controlled_exactly():
    """Enumerate every sign pattern of fixed magnitudes (the whole null
    distribution). The share with p <= alpha may never exceed alpha."""
    for mags in ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [1, 1, 1, 1, 1, 1, 1, 1], [1, 1, 1, 10, 10, 100, 0.1, 5, 5]):
        ps = [sign_flip_p([s * m for s, m in zip(signs, mags)]) for signs in itertools.product((1, -1), repeat=len(mags))]
        for alpha in (0.01, 0.05, 0.1, 0.25, 0.5):
            assert sum(p <= alpha for p in ps) / len(ps) <= alpha + 1e-12, (mags, alpha)
        assert min(ps) == 1 / 2 ** len(mags) if len(set(mags)) == len(mags) else True


def test_power_grows_with_effect_and_sample():
    rng = random.Random(5)
    def power(effect, n, trials=300):
        return sum(sign_flip_p([rng.gauss(effect, 1) for _ in range(n)]) <= 0.05 for _ in range(trials)) / trials
    assert power(0, 12) <= 0.09
    assert power(0.5, 12) < power(1.0, 12) < power(2.0, 12)
    assert power(1.0, 6) < power(1.0, 16)
    assert power(2.0, 12) > 0.95


def test_monte_carlo_branch_agrees_with_exact_and_is_reproducible():
    rng = random.Random(3)
    d = [rng.gauss(0.4, 1) for _ in range(EXACT_MAX_PAIRS)]
    exact = sign_flip_p(d)
    big = d + [1e-9]                      # one negligible extra pair forces the Monte Carlo branch
    mc = sign_flip_p(big, seed=1)
    assert mc == sign_flip_p(big, seed=1) and mc != sign_flip_p(big, seed=2)
    assert abs(mc - exact) < 0.01
    assert sign_flip_p([1] * 30, draws=1000) == 1 / 1001     # never zero


def test_rejects_bad_input():
    for bad in ([float("nan")], [1, float("inf")], [float("-inf")]):
        with pytest.raises(ValueError):
            sign_flip_p(bad)


def test_holm_textbook_example():
    adj = holm({"a": 0.01, "b": 0.04, "c": 0.03, "d": 0.005})
    assert adj == pytest.approx({"d": 0.02, "a": 0.03, "c": 0.06, "b": 0.06})


def test_holm_properties():
    rng = random.Random(9)
    for _ in range(300):
        ps = {str(i): rng.random() ** 3 for i in range(rng.randint(1, 9))}
        adj = holm(ps)
        m = len(ps)
        assert set(adj) == set(ps)
        for k in ps:
            assert ps[k] <= adj[k] <= min(1.0, m * ps[k]) + 1e-15      # between raw and Bonferroni
        order = sorted(ps, key=ps.get)
        assert [adj[k] for k in order] == sorted(adj[k] for k in order)   # monotone in the raw p
        assert holm(dict(reversed(list(ps.items())))) == adj              # order of input irrelevant
    assert holm({"x": 0.03}) == {"x": 0.03} and holm({}) == {}
    assert holm({"a": 1.0, "b": 0.9}) == {"a": 1.0, "b": 1.0}
    with pytest.raises(ValueError):
        holm({"a": 1.2})


def test_holm_controls_familywise_error_under_the_global_null():
    """Eight independent true nulls, sign-flip p-values, many repetitions:
    the chance of any rejection must stay near or below alpha."""
    rng = random.Random(11)
    false_alarms = 0
    trials = 1500
    for _ in range(trials):
        ps = {str(j): sign_flip_p([rng.gauss(0, 1) for _ in range(8)]) for j in range(8)}
        false_alarms += min(holm(ps).values()) <= 0.05
    assert false_alarms / trials <= 0.05 + 3 * (0.05 * 0.95 / trials) ** 0.5


def test_split_alpha_keeps_the_overall_rate():
    assert split_alpha(0.05, 1) == 0.05 and split_alpha(0.05, 3) == pytest.approx(0.05 / 3)
    rng = random.Random(13)
    # Peeking after 8, 16 and 24 null pairs and stopping at the first "win":
    looks, trials = (8, 16, 24), 1500
    naive = split = 0
    for _ in range(trials):
        d = [rng.gauss(0, 1) for _ in range(24)]
        ps = [sign_flip_p(d[:k], seed=1, draws=4000) for k in looks]
        naive += min(ps) <= 0.05
        split += min(ps) <= split_alpha(0.05, 3)
    se = 3 * (0.05 * 0.95 / trials) ** 0.5
    assert split / trials <= 0.05 + se
    assert naive / trials > 0.05 + se          # the problem the split exists to solve is real
    for bad in ((0.05, 0), (0, 3), (1, 3)):
        with pytest.raises(ValueError):
            split_alpha(*bad)


# ---- sign test ---------------------------------------------------------------
from headroom.stats import sign_test_p


@pytest.mark.parametrize("diffs,p", [
    ([], 1.0), ([0, 0.0], 1.0), ([1], 0.5), ([-1], 1.0),
    ([1, 1, 1], 1 / 8), ([1, 1, -1], 4 / 8), ([-5, -5, 0.001], 7 / 8),
    ([3] * 10, 1 / 1024), ([1e-12, 1e9, -7], 4 / 8),
])
def test_sign_test_known_values(diffs, p):
    assert sign_test_p(diffs) == p


def test_sign_test_equals_sign_flip_on_signs_and_ignores_magnitude():
    rng = random.Random(5)
    for _ in range(200):
        d = [rng.choice((-1, 0, 1)) * rng.uniform(0.001, 1000) for _ in range(rng.randint(0, 14))]
        signs = [(x > 0) - (x < 0) for x in d]
        assert abs(sign_test_p(d) - sign_flip_p(signs)) < 1e-12
        assert sign_test_p(d) == sign_test_p(signs) == sign_test_p(d + [0, 0])


def test_sign_test_is_exact_for_many_pairs_and_holds_its_level():
    assert sign_test_p([1] * 60) == 2.0 ** -60
    rng = random.Random(9)
    hits = sum(sign_test_p([rng.gauss(0, 1) for _ in range(60)]) <= 0.05 for _ in range(4000))
    assert hits / 4000 <= 0.05 + 0.011      # discrete test: at or under nominal


def test_sign_test_rejects_nan():
    with pytest.raises(ValueError):
        sign_test_p([1.0, float("nan")])
