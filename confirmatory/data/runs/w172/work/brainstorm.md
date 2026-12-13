# apdisc: minimise E = sum_{d>=1} sum_{m>=1, md<=650} (x_d + x_2d + ... + x_md)^2 over x in {+-1}^650

Reformulation: E = x^T A x with A symmetric, A[i][j] = sum_{d | gcd(i,j)} (floor(650/d) - max(i,j)/d + 1).
A is positive semidefinite (sum of rank-one "prefix" vectors), E is an even integer-valued quadratic form.
Flipping x_i changes E by delta_i = -4 x_i (Ax)_i + 4 A_ii, so gradient updates are O(n) per flip.
Recursive structure: E(x) = E(even-indexed subsequence) + (contribution of odd d).  Lower bound ~ sum_d ceil(M_d/2) ~ 2275.

## Ten approaches
1. **Simulated annealing on the hypercube with incremental Ax.** delta_i = -4 x_i (Ax)_i + 4 A_ii; after flipping i, Ax -= 2 x_i A[:,i]. O(n) per proposed flip -> millions of flips/s in C. Geometric/custom cooling, restarts, keep best.
2. **Tabu search / steepest descent with random restarts.** Pick best (or first improving) single flip, forbid reversal for a tenure; escapes local optima deterministically.
3. **Greedy sequential construction.** Set x_1..x_650 one at a time, choosing the sign that minimises the partial energy of all already-complete terms; gives a decent seed in microseconds.
4. **Structured seeds.** Alternating, Thue-Morse, (-1)^{v_2}, Legendre/Liouville-like, random, and "Rudin-Shapiro" sequences; use as SA starting points, keep the best.
5. **Spectral / SDP relaxation + randomised rounding.** Minimise x^T A x over the sphere (smallest eigenvector), round to +-1 and then polish with SA.
6. **Goemans-Williamson style random hyperplane rounding** of the eigenvector solution, many samples, each polished.
7. **Dual / lower bounds.** Use the LP/SDP bound (sum of smallest eigenvalue * n) plus combinatorial bounds (sum_d ceil(M_d/2)) to know how far from optimal we are and when to stop.
8. **Population / genetic search.** Keep a pool of local optima, cross them over (per-position majority + mutation), polish each child with SA; exploits shared structure of good solutions.
9. **Large-neighbourhood search.** Enumerate all 2^k settings of k (k<=20) consecutive or random positions exactly (or via DP over the induced sub-form) while keeping the rest fixed -> exact block optimisation.
10. **Exact branch and bound / DP.** Too large for 650 vars, but a small exact solve (e.g. meet-in-the-middle over 20 vars) is useful inside LNS.

## Chosen plan
Primary: (1) SA in C with incremental gradient, seeded by (3)+(4), followed by (2) tabu polish, then (9) LNS block-exact improvement. Use (7) for a sanity bound.
