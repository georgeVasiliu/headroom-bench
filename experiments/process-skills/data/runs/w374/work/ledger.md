# Ledger — apdisc (n=650, minimize E = sum_{d,m} S(d,m)^2)

LB0 = sum_d ceil(floor(650/d)/2) = 2383.  Final answer: E=3919 (score 255167).

- B1 "pure alternating is good" — KILLED. Even d give all-(-1) subsequences, f_2~1.1e7.
- B2 "random/local search gets near-optimal" — KILLED. Random E~3.5e5; single-flip ILS stalls at 9179.
- B3 "number-theoretic construction (Liouville, v_2, periodic block) wins" — KILLED. Any period-P word
  makes d=P a constant subsequence (cost ~k^3/3). Exact optima for small n show no periodic law.
- B4 "energy dominated by a few low-d terms" — KILLED. Exact optima for n=8..56 are near-optimal for
  EVERY d (f_d/k_d ~ 0.5-1.2), i.e. all progressions are nearly alternating at once.
- B5 "exact optimum is close to LB0" — SUPPORTED. Exact B&B (per-d walk bound minf) for n<=56 gives
  E_opt/LB0 = 1.26-1.30, excess ~0.65n => target ~2800-3200 for n=650.
- B6 "beam search scored by E + sum_d minf(t_d, remaining) is the right tool" — SUPPORTED. E=4615
  (W=2000) -> 3959 (W=20k) -> 3919 (W=60k); wider (W=120k) is worse: beam saturates.
- B7 "the beam solution can be improved locally" — KILLED. Exhaustive exact optimisation of every
  18- and 20-position window finds no improvement; ILS (11k rounds) finds none. Bottleneck = beam score.
- B8 (open) "a rollout / fixed-suffix exact completion score would break the beam plateau" — untested
  (no budget); this is the natural next lever.
