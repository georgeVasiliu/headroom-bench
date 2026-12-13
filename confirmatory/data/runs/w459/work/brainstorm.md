# acorr (n=178 binary sequence, minimize E = sum C_k^2) — brainstorm

Score = floor(1e6 * 178^2/(2E)) = 1e6 * merit factor F. Baseline all-ones: E=1864105, score 8498.
Best known LABS merit factors near n=178 are ~9.3-9.8, so target score ~9.3e6-9.8e6.

Approaches considered:

1. **Simulated annealing on the full sequence** with O(n) delta evaluation of a single flip
   (C_k update: dk = -2 a_j (a_{j+k}+a_{j-k}), dE = 4*sum s(s - a_j C_k)). ~1e6+ steps/s in C,
   many geometric-cooling restarts. Simple, proven for LABS.
2. **Tabu search over the full O(n^2) neighborhood** (steepest descent with tabu tenure +
   aspiration). Each scan costs 178*178 ops; strong but ~178x fewer iterations than SA.
3. **Iterated local search**: steepest descent to local optimum, perturb by flipping k random
   bits, descend again, keep global best. Cheap to add alongside SA.
4. **Skew-symmetric restriction** (a_{n+1-i} = (-1)^{i+1} a_i, n even): forces all even-shift
   C_k = 0, halving the number of terms; search over 89 free variables only. Strong prior for
   even n; can be seeded then relaxed by free SA.
5. **Algebraic constructions**: Legendre sequences (p = 179 prime, p ≡ 3 mod 4), rotations/
   truncations of Legendre/m-sequences, Rudin-Shapiro, Barker-derived, Rotman sequences,
   then local polish. Legendre merit factor ~6, usually beaten by SA.
6. **Genetic / memetic algorithm**: population of sequences, crossover (uniform or one-point),
   plus local search on offspring. Good results in literature but heavy bookkeeping.
7. **Integer programming / SDP or branch-and-bound exhaustive**: provably optimal but
   hopeless at n=178 (search space 2^178).
8. **Coordinate descent with plateau moves** (accept zero-delta flips to escape plateaus) —
   similar to tabu, simpler.
9. **Multi-start SA seeded from skew-symmetric / Legendre / random sequences** and from the
   best sequence found so far (reheating), plus polarity-preserving moves (flip pairs).
10. **Reversal/complement/rotation equivalences + "shift neighborhood"**: exploit that E is
    invariant under reversal and global sign flip; try shifted/altered structures of the best
    sequence (delete/reinsert a symbol = "shift" moves).

Chosen: (1) + (3) + (4) in one C program: fast SA with O(n) flip deltas, geometric cooling,
random restarts, skew-symmetric seeding, and an ILS pass; keep global best on disk at all times.
Fall back to a tabu/steepest-descent polish if SA plateaus.
