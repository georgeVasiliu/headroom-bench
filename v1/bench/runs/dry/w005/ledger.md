# Ledger (lpack, 28 circles, max sum of radii)

- B1 [open] SLSQP (smooth constraints, analytic Jacobian) from a start converges in <3 CPU-s and gives >4.0. Kill: >6 s per solve or typical result <3.9.
- B2 [open] Hex-lattice-seeded starts beat uniformly random starts on average. Kill: best/mean of random starts >= hex starts.
- B3 [open] Local optima are tightly clustered (spread <1%), so brute multistart saturates fast; perturbing the best (basin hopping) gains more per CPU-s than fresh starts. Kill: fresh starts keep producing new bests at same rate as hops.
- B4 [open] Best solutions have nearly equal radii (max/min < 1.5). Kill: best found has max/min > 1.5 -> seed with deliberately mixed sizes.
## Round 1 (multi 22s) / Round 2 (hop 45s)
- B1 supported: ~0.12 CPU-s per solve, scores 4.25-4.38. -> can afford ~1000+ solves; exploit volume.
- B2 supported: hex mean 4.355 / max 4.383 vs random mean 4.307 / max 4.354. -> drop random starts.
- B4 KILLED: every good solution has rmax/rmin ~ 2 (0.10 .. 0.22). -> equal-radius thinking dropped; hop moves must allow size swaps / relocation, starts keep free radii.
- B3 half-killed: hop from best gave +0.013 in 6 hops then nothing in 560 (annealing acceptance drifted, 354/566 accepted). Single-chain hopping saturates. -> plan: many short greedy chains from screened hex starts ("mix"), not one long chain.
- B6 [open] Short greedy hop chains (stop after K fails) from hex starts within thr of best beat the single chain result 4.3962 within 50 CPU-s. Kill: no chain exceeds 4.3962.
## Round 3/4 (mix; round 3 was killed by my own wall-clock timeout, ~28 CPU-s not logged by runner -> I count it as spent)
- B6 KILLED: 33 chains, none above 4.39617; the same optima recur from independent starts (4.39030 x3, 4.39292 x2, 4.39617 x2). The regular-hex-start + hop neighbourhood is saturated. -> stop spending on this family; change the START family.
- B7 [open] Anisotropically strained hex starts (stretch 0.84-1.2) reach basins the regular hex family cannot, giving > 4.39617 in 30 CPU-s. Kill: none above 4.39617 -> conclude 4.396 is near the ceiling for this method, finish with a short polish.
- B5 supported: circle (1.033,0.796,r=0.204) is tangent to the y=1 edge right at the re-entrant corner; 5 corner constraints active.
## Round 5/6
- B7 KILLED: strained-hex starts fall into the same basins (4.37765, 4.37878, 4.39030, 4.39292 recur); none above 4.39617. -> start-family search abandoned; last budget on a new move type from the best.
- B8 KILLED: regional re-pack of 3-7 neighbouring circles finds something better. 655 hops, 474 returned to exactly 4.39617, 0 improvements. 4.39617 is a deep, robust optimum for every neighbourhood tried.
- Stop: runner shows 34.9 s left, but ~28 s of the killed round-3 run was not logged, so effective budget is spent.
- B5 [was] The re-entrant corner (1,1) is touched by a circle in good solutions (not wasted space). Check on best.
