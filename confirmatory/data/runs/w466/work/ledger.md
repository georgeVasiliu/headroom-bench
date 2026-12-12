# Ledger — apdisc (n=650, minimise sum of squared AP prefix sums)

Score = floor(1e9/E). Final: E=6315, score 158353.

Beliefs:
1. "Alternating (+-+-...) is a good sequence" — KILLED. E=13,817,483 (score 72): even-d APs become constant.
2. "Random sequences are a decent baseline" — KILLED as a target: mean E=356,047 (score ~2800).
3. "Multiplicative x (x_id = x_d x_i, e.g. Liouville) is the right structure" — PARTLY killed.
   Liouville E=148,043; greedy over the 118 prime signs gave E=17,079 (score 58,551). Much better than
   random, but the best multiplicative base cannot approach the per-d lower bound (multiplicativity
   forces |P_5|>=2 etc.), and single-spin search escaped it to 7,083.
4. "The optimum is ~1.2x the trivial bound sum_d ceil(L_d/2)" — killed for large n by scaling test.
   Brute force: n=26 E=66 vs lb=54 (1.22); n=28 72/60 (1.20). Tabu search ratios: n=100 1.58,
   n=200 2.33, n=400 3.49 — the ratio grows, so n=650 is far above 1.2*2383.
5. "Sturmian/Beatty sequences x_i=(-1)^floor(i*alpha) keep every AP balanced" — KILLED.
   Best over 200k alphas: E=23,583 (avg S^2=5.5). Bounded but not near-alternating.
6. "Myopic greedy (at step i pick x_i = -sign(sum_{d|i} prefix_d)) + local search is the strongest
   practical approach" — SUPPORTED. Randomised-tie greedy (many restarts) + tabu search reached
   E=6315 from 7,083, i.e. 2.6x better than the best multiplicative solution.

Method that mattered: incremental energy bookkeeping (suffix sums SS[d][i], T[k]=sum_{d|k}SS[d][k/d],
delta_k = 4*N_k - 4*x_k*T_k) makes a full steepest-descent sweep ~4.4k ops, so millions of flips run
in seconds; plus randomised-greedy restarts for good starting points.
