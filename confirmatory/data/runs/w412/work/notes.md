# Representations
1. Sequence a in {+-1}^178, minimize E = sum C_k^2. Space 2^178. Direct local search (single-flip tabu).
2. Quasi-skew-symmetric class for even n: a[n-1-j] = (-1)^(j+1) a[j], j=0..n/2-1. 2^89 candidates, half the autocorrelations vanish. Moves = mirrored pair flips. Checked: contains optima for n=4 (E=2), n=6 (E=7), n=8 (E=8).
3. Autocorrelation vector view: delta of flip computed in O(n) via s_j and T_j.

# Plan
- Fast C tabu search, both modes, compare at n=178, then spend budget on winner.
- Save best solution to disk on every improvement.
