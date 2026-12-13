# Brainstorm: minimise E = sum_{k=1}^{177} C_k^2 for a ±1 sequence of length 178

Score = floor(1.5842e10 / E) = 1e6 * merit factor F, F = n^2/(2E). So we want max merit factor.
Asymptotic upper bound F<=12.32 (Golay). Best known binary sequences for n~178 have F ~ 9-9.5
(E ~ 1600-1750). Random sequences: F ~ 1.

Approaches considered:
1. **Tabu search on single-element flips** (classic for merit factor; Mertens/Baden style). Maintain
   C_k and E; each step evaluate all n flip deltas in O(n^2) but with symmetry k<=max(i,n-1-i) it is
   ~n^2/2 ops; pick best non-tabu flip; tenure random 5..15; aspiration if it beats global best.
   Very simple, known to reach F~9 for n~100-200. -> CHOSEN as the workhorse.
2. Simulated annealing on single flips with geometric cooling + restarts. Works but slower than tabu
   for this rugged landscape.
3. Steepest-descent (best-improvement) with random restarts: gets stuck at F~6-7 for n=178, used only
   as a cheap initialiser.
4. Step-by-step greedy append (choose sign minimising partial energy) for n up to ~60 only; use it to
   seed (bad for large n alone).
5. Legendre / Jacobi / m-sequence seeds (n=178=2*89, 89 prime -> Legendre sequence length 89, rotations)
   as structured starts; F~6 before search, but good basin. Combine with approach 1.
6. Memetic algorithm: population of local optima, uniform crossover on "flip sets", then tabu polish.
   More complex, modest gain over 1 in the time we have.
7. Exact branch-and-bound / exhaustive for n=178: hopeless (2^178).
8. Two-flip (pair) neighbourhood local search: 4x cost per step, escapes some traps; can be an
   occasional "kick".
9. Solving via DFT: E = sum |A_k|^2 of aperiodic autocorrelation; use spectral formulation to
   evaluate E fast — no advantage for n=178, O(n^2) direct is fine.
10. Long tabu runs with adaptive tenure (reactive tabu) and perturbation restarts from the incumbent
    best (iterated local search). -> Combined with 1.

Chosen plan: C implementation of tabu search (approach 1) with iterated-restart around best
(approach 10), int arithmetic, padded arrays for branch-free flips, and 1+2-flip polish.
Write every new global best to /work/best.txt immediately.
