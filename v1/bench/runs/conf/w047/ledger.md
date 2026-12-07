# Ledger (tricover 31x16 ternary)

Reference numbers: random array expects 27*(1-(26/27)^31) = 18.6/triple -> ~10430. Cap 27/triple -> 15120.

- B1 [killed] Unstructured SA from random beats an algebraic start (27 codewords of 3-dim ternary code on PG(2,3) points + 4 extra rows) at equal SA time. Evidence: same schedule (T 0.8->0.15, 12 s): random 12570, algebraic 13133. Plan change: structure matters -> either start algebraic or anneal hot enough to crystallise.
- B2 [supported] numpy delta SA >= 50k evals/s. Evidence: ~180k/s.
- B5 [supported, new from surprise] The cold run froze before T=0.4; the useful temperature range is much hotter. Evidence: T 2.0->0.4 from random gives 13147; T 3.5->0.9 shows a sharp transition at T~1.5 (12640 -> 13100 in one 5 s window), final 13149. Random start reaches the same ~13140 basin as the algebraic start once it passes T~1.5 slowly. Plan: spend budget only in T in [1.7, 0.5].
- B3 [open] Final quality is limited by within-crystal schedule, not seed: re-annealing the best (T 1.25->0.5) improves it beyond 13149. Kill: no gain -> use remaining budget on fresh seeds through the transition instead.
- B4 [supported] Single-cell flips suffice; columns come out balanced (9-12 per symbol) without swap moves.
- B6 [open] All crystals land in 13130-13150; no seed gives > 13170. Kill: a fresh seed with slow cooling 1.8->1.0 gives > 13170 -> then invest everything in seeds.
