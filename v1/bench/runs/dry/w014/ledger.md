# Ledger
- B1 [supported] Induced 77-vertex subgraph of PG(2,7) incidence graph beats triangle/PG(2,5) constructions. Evidence: SA gives 238 (target 240 missed, kill line 205 far cleared).
- B2 [killed] Extra (triangle) edges can be added to a near-optimal induced subgraph. Evidence: greedy augmentation added 0 on 3323 subsets with 234..238 induced edges. -> dropped augmentation, tried other hosts.
- B3 [supported] SA over subsets converges: ~260 restarts all 237/238; 1.5M-iteration runs also 238.
- B4 [killed] Edge-level local search (remove 1 or 3, re-add) improves: 0 accepted moves, not even plateau, in ~6800 tries. Graph is rigid -> abandoned edge-level search.
- B5 [killed] A larger host (PG(2,8), PG(2,9)) gives more freedom and more edges. Evidence: 231 and 226. -> stay with q=7.
- Final: 238.
