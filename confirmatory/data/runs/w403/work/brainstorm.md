# Brainstorm: minimise E = sum_{d,m: md<=650} S(d,m)^2

Observations:
- E = x^T A x is a quadratic form in x in {+-1}^650, A[i][j] = sum_{d | gcd(i,j)} (L_d - max(i/d,j/d) + 1), L_d = floor(650/d).
- Diagonal sum = 4321 (number of pairs). Parity: S(d,m) == m (mod 2), so S^2 >= m mod 2.
  => trivial lower bound LB = #{(d,m): m odd} = sum_d ceil(L_d/2) (~2100-2200).
- E must be at least the number of pairs with odd m; achieving it means every partial sum is 0 or +-1.
- Pure alternating sequence is optimal for d odd but catastrophic for d even (d=2 term alone ~1.1e7).
- Completely multiplicative x (x_{id}=x_i x_d) reduces to E=sum_d A(floor(650/d)) but forces random-walk-like T_m -> ~3e5. Bad.

Approaches:
1. Simulated annealing on 650 spins with incremental delta evaluation (main plan).
2. Steepest-descent / tabu search with random restarts.
3. Start from structured seeds: alternating, period-4 (+ + - -), period-8, random, Thue-Morse, Legendre/Liouville signs; SA from each.
4. Spectral / SDP-ish initialisation: take leading eigenvector(s) of -A, sign them, then local search.
5. Iterated local search: local optimum -> random k-flip kick -> descend; keep best.
6. Large-neighbourhood: fix a block of indices, exhaustively optimise a window (e.g. 20 bits = 1M) exactly by Gray-code incremental deltas.
7. Row-by-row exact 1D sweeps: for each i choose sign minimising E given others (coordinate descent), plus random tie-breaking.
8. Multi-scale / multiplicative ansatz families (x_i = f(v_2(i)) * something) as seeds only.
9. Genetic / population annealing: keep pool of good sequences, crossover + SA.
10. QUBO heuristics: parallel tempering (replica exchange) SA at many temperatures to escape local minima.

Chosen plan: (1)+(3)+(5)+(10): parallel-tempering SA in C with incremental deltas, many restarts, keeping best solution on disk; then polish with exact window optimisation (6) and steepest descent (2).
