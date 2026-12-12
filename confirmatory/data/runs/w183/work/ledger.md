# Ledger

- B1: A local-search (single-flip) descent with O(1) delta from maintained G_i array can reach E far below
  Thue-Morse (80171) and random (96883). status: supported (SA 3s -> 25211).
- B2: The achievable optimum is close to the parity lower bound ~2383 (i.e., within 2x). open.
- B3: Long SA / reheating from best start keeps improving E monotonically; temperature ~ a few units is
  near-optimal for the delta scale. open.
- B4: A structured (fractal/2-adic) construction beats pure local search. open (untested).

## Final state
- Best E=5495 (score 181983). Key finding: ILS with plateau/slack acceptance (accept local opt if
  E <= curE+100) plus 1-flip best-improvement descent; slack was the load-bearing ingredient
  (no slack stuck at ~6115, slack=100 reached 5503 then 5495).
- Structure of good solutions: every progression's prefix sums in {0,+-1} except sparse, tightly
  paired "defect" pairs; ideal 2-coloring constraint x_{d(2r-1)} = -x_{2dr} is unsatisfiable (triangles
  like 9-10-12), lower bound 2383 is loose.
