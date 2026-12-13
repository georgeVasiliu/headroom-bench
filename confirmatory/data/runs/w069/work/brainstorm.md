# acorr: n=178 binary sequence, minimise E = sum_{k=1}^{177} C_k^2

This is exactly the LABS (Low Autocorrelation Binary Sequence) problem, minimising
energy instead of maximising merit factor F = n^2/(2E). Score = 1e6 * F (floored).
Random sequences give E ~ n(n-1)/2 = 15753 (F ~ 1); good solutions have E ~ 1750-1900
(F ~ 8.5-9.5). Only ONE cpu core, 240 CPU-seconds total, so constant factors matter.

## Approaches brainstormed

1. **Random restarts + steepest descent** (flip the bit with best delta E until local
   min). Full neighbourhood scan is O(n^2) ~ 3.2e4 flops per step; ~1e5 flips max in
   budget. Simple but weak/too slow per step.
2. **Simulated annealing**, single-bit moves, O(n) incremental delta-E per move
   (~1e3 flops) => ~5e6 moves/s. Needs temperature tuning over a huge energy range
   (15753 -> 1760).
3. **Tabu search** with fixed tenure + best-of-neighbourhood; good published results
   for LABS but O(n^2) per step.
4. **Late Acceptance Hill Climbing (LAHC)**: parameter-light (history length L), one
   O(n) evaluation per move, very competitive on LABS-like landscapes. => primary
   candidate.
5. **Iterated local search**: steepest-descent to local min + random k-bit kick,
   keep best. Cheap per kick but each descent costs ~30 full scans.
6. **Extremal optimisation (EO)** rank-based: flip a bit chosen with power-law
   probability on its "fitness" (delta E), occasionally uphill. Published near-record
   LABS results; needs good incremental delta-E.
7. **Self-avoiding walk (SAW)** on the hypercube (Boehmer): flip the bit maximising
   the improvement while forbidding recently visited solutions. Record-setting but
   memory hungry / O(n^2) scans.
8. **Constructive seeds**: Legendre sequences, m-sequences, Rudin-Shapiro,
   Barker/turyn-derived sequences, then local search. Typically F ~ 3-6, worse than
   local search from random for n=178, but a useful extra restart seed.
9. **Skew-symmetric restriction** (a_{n+1-i} = (-1)^{i+1} a_i): halves the search
   space and gives excellent F, but only exists for ODD n. n=178 is even, so only
   usable as a seed for n=177/179 + local search. Low priority.
10. **Memetic / genetic algorithm** with local search + crossover of good solutions.
    Extra machinery, modest gains over LAHC in this time budget.
11. **Exact / branch-and-bound / SDP relaxation + rounding**: exact optimum for n=178
    is hopeless; SDP rounding is not competitive for LABS.
12. **Portfolio multi-strategy search**: alternate restarts with different LAHC
    history lengths L (and SA phases), keep global best. Robust against bad tuning.
    => combined with (4) and a final steepest-descent polish.

## Chosen plan
Write a C program: O(n) incremental delta-E via a zero-padded sign array (branch-free
inner loop), LAHC as the main engine with a portfolio of history lengths, random
restarts, always tracking the global best (written to disk immediately when improved),
plus a final full-neighbourhood steepest-descent polish. Verify with verify.py.
