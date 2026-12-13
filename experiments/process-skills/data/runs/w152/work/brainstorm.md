# Brainstorm: minimising E = sum_{d,m: md<=650} S(d,m)^2

E is a positive definite quadratic form x^T A x over x in {+-1}^650, with
A_ij = sum_{d | gcd(i,j)} ( floor(N/d) - max(i,j)/d + 1 ),  N = 650.
(Each term S(d,m)^2 = (sum_{i<=m} x_{id})^2 contributes to A_ij for i,j <= floor(N/d)
with weight (floor(N/d) - max(i,j) + 1).)

Random x gives E ~ sum_d L(L+1)/2 with L = floor(N/d)  =>  ~ 3.5e5  (score ~2800).
Parity lower bound: every pair with m odd contributes >= 1 => E >= sum_{m odd} floor(N/m) ~ 2500.
So a huge range lies between LB and random.

## Ten approaches
1. **Simulated annealing on single-spin flips** with incremental delta (delta_k = -4 x_k h_k,
   h_k = sum_{j!=k} A_kj x_j; update h_j -= 2 A_kj x_k in O(N)). Many restarts, geometric
   cooling, keep global best. Simple, robust, cheap.
2. **Iterated local search / greedy descent + kicks** (flip best negative delta until local min,
   then perturb k random spins, keep if improved, else accept with some rule / restart).
3. **Tabu search** with 1-flip neighbourhood and tabu tenure, aspiration criterion.
4. **Spectral / SDP relaxation**: min over ||x||^2=N of x^T A x = N*lambda_min(A); round the
   min-eigenvector (sign or randomised rounding), then polish with local search. Gives a
   sanity lower bound and possibly good starting points.
5. **Structured constructions**: periodic patterns of period 2^k (e.g. Rudin-Shapiro,
   Thue-Morse, Legendre symbol / quadratic-residue sequence, paperfolding) whose AP sums are
   provably small; test each and polish with local search. Good seeds / upper-bound intuition.
6. **Hierarchical / recursive block construction**: force zero sums of blocks so that
   sum-of-squares along each d stays low; solve small blocks exactly by DP and recurse.
7. **Exact DP on subsequence structure**: for the last (large) d, contributions are tiny;
   maybe optimise the first ~2^k positions by branch and bound with the quadratic form.
8. **Continuous relaxation + rounding**: relax x to [-1,1], minimise with projected gradient,
   then randomised rounding + local search (a poor-man's SDP).
9. **Cluster / multi-flip moves**: propose flipping a pair (i,j) chosen by largest |A_ij|
   gain, i.e. 2-flip local search to escape 1-flip local minima.
10. **Genetic / memetic algorithm**: population of local optima, crossover by taking half of
    one parent + half of other, then local search; diversity by Hamming distance.

## Chosen plan
Approach 1+2+4+5+9 combined: C implementation of SA with incremental deltas and 1-flip and
2-flip moves, restarts from (a) random, (b) spectral rounding, (c) structured sequences;
save the best found sequence to disk continuously. SA on a 650-variable dense PSD QUBO is the
most promising practical route; the structured seeds hedge against SA getting trapped in a
high plateau region.
