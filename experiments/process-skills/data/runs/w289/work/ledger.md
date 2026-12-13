# Ledger — acorr (LABS n=178)

Task: minimise E = sum_{k=1}^{177} C_k^2 for a +-1 sequence of length 178. Score = 15842000000 // E.
Reference points: all-ones E = 1,864,?  (score 8498). Legendre/rotated-Legendre (n=178 = 179-1, 179 prime) gives merit factor ~6.34 -> E ~ 2500.

## Beliefs
1. (open) A plain tabu search over the full 2^178 space, run long enough, reaches E <= 2000.
   Evidence: 6 s run with stallLimit 20000 -> E=2889 (F=5.5). Need better tuning / longer runs.
2. (open) Skew-symmetric restriction (a_{n+1-i} = (-1)^{i+1} a_i, 89 free bits, C_k=0 for odd k) gives lower E than full space.
   Evidence: early buggy run E=3921 (invalid bookkeeping, needs retest).
3. (open) Search speed is not the bottleneck: ~200k iterations/s at n=178 is plenty; search quality (tenure, restart policy, memetic recombination) is.
4. (open) Merit factor ~9 (E ~ 1760) is reachable by good heuristics at n=178 (state of the art reports F ~ 9-10 for n in 100..200).
5. (open) Multi-bit moves / perturbation restarts beat pure random restarts.
