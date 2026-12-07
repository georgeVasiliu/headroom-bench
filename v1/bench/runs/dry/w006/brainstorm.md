# Brainstorm: 28 circles in L, maximize sum of radii

1. Multi-start SLSQP on (x,y,r) with exact smooth constraints (pair d^2 >= (ri+rj)^2, walls, C1 corner constraint), analytic Jacobians.
2. Basin hopping on top of 1: perturb the best solution (relocate smallest circles, jitter) and re-polish.
3. Penalty-method gradient descent (Adam) with growing penalty weight, then polish.
4. Hand-built hex lattice of equal circles fitted to the two rectangles, then local optimisation.
5. Greedy: repeatedly insert the largest circle that fits (Apollonian style) - good for few big circles, bad for sum of radii at fixed n.
6. Physics "inflate and repel" simulation (Lubachevsky-Stillinger growth) then polish.
7. Decompose L into 2x1 rectangle + 1x0.6 rectangle, use known good rectangle packings for each, then jointly relax across the seam.
8. LP-iteration: fix centres, solve LP for radii (linear in r given centres), alternate with centre moves.
9. Simulated annealing on centres with LP radii as the inner evaluation.
10. Symmetric/structured ansatz: rows of alternating sizes (large circles with small ones in the gaps), parameterised and optimised.

Pick: 1 + 2 (start seeds from best-candidate sampling and jittered hex grids = 4/6 flavour). SLSQP gives exact KKT local optima cheaply for 84 variables; diversity from many starts, then basin hopping in the remaining budget. Final: shrink radii by ~1e-9, exact Fraction check in-script before overwriting solution.txt.
