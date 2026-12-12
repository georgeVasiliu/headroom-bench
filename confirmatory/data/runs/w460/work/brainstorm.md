# Brainstorm: 10 approaches to minimizing E (N=650, +-1 sequence)

1. **Random / alternating baselines.** Alternating is catastrophic (13.8M) because even d see a constant
   subsequence; random is ~3-4e5. Only useful as a sanity scale. (LB from parity: E >= 2383.)

2. **Completely multiplicative x (Liouville-like, x_{jd}=x_j x_d).** Then S(d,m)=x_d * P_m with P the prefix
   sums of x, so E = sum_d C(floor(N/d)) is independent of the multiplicative structure; but |P_m| ~ sqrt(m)
   gives E ~ 1.5e5. Rejected.

3. **Recursive halving construction** x_{2i-1}=x_i, x_{2i}=-x_i. Makes d=1,2,4,8,16 exactly optimal but
   wrecks odd d (d=3 costs 39612): E=80171. Teaches the key conflict but is not competitive.

4. **Exact reformulation via u_i = (-1)^i x_i.** Every per-pair optimality condition "x_{2jd} = -x_{(2j-1)d}"
   becomes a *signed equality* u_a = +-u_b. So the LB 2383 is attained iff a signed graph (1938 edges,
   650 vertices, one connected component, 605 frustrated edges in greedy order) is balanced. It is not.
   The problem is therefore a weighted-frustration (MaxCut-like) problem: violations must be placed where
   k_d = floor(N/d) is small (large d) and near the end of each progression, where they cost ~4 each.

5. **Greedy weighted-frustration / union-find with parity.** Satisfy constraints in decreasing weight
   (increasing d), violate the rest: E=33983. Good structure but poor numerically.

6. **Simulated annealing on the S(d,m) table** with O(sum_{d|i}(k_d-i/d+1)) delta updates: E=18459.

7. **Tabu search with the maintained gradient g = A x** (delta_i = -4 x_i g_i + 4 A_ii, O(1) scan +
   ~1000-op column update): E~11300-13000; best single-flip framework.

8. **Pair-flip (2-opt) descent** using Delta_ij = Delta_i + Delta_j + 8 x_i x_j A_ij, with
   A_ij = sum_{d|gcd(i,j)} (k_d - max(i,j)/d + 1): huge gain (13691 -> 9031). **Chosen core move.**

9. **Iterated tabu + 1-flip/2-flip descent cycles (ILS with kicks from the best).** Chosen overall method:
   kick (3..80 random flips) -> tabu phase (single flips, tenure ~4+U[0,20)) -> alternate steepest 1-flip
   and first-improvement 2-flip descent to a joint local optimum. E=6775 (score 147601).

10. **Candidate-list 3-flip descent** (cheapest 70 single-flip candidates) and **threshold-accepting ILS**
    for further intensification: 3-flip found no improvement (solution is a strong 2-flip local optimum);
    threshold ILS was started but the CPU budget ran out.

Winner: (9), with (8) as the crucial ingredient — the squared-prefix-sum landscape is full of 1-flip local
optima that pair moves escape. Final: E=6775, 823 violated signed constraints out of 1938, costs spread
over small d (d=1:801, d=2:511, d=4:485, d=3:284).
