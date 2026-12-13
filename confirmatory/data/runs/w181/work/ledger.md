# Ledger — acorr (LABS, n=178)  FINAL

Score = floor(1.5842e10 / E). Final: E=2297, score 6,896,821 (merit factor F = 178^2/(2E) = 6.90).

Beliefs:
1. killed — "O(n)-delta single-flip SA/threshold/record-to-record reaches F>=8 in ~150 s": all modes
   plateaued at E~2750-3050 (F~5.3-5.8) after 4-10 s each; long runs did not improve materially.
2. supported — full-neighbourhood tabu (AVX2 int16 madd dot products, ~700-800k steps/s) beats
   random-single-flip SA per CPU-second: E=2761 (8 s) vs 3001 (10 s) for record-to-record.
   Tenure small (5) >> large (40-130); iterated restarts from best+perturbation > one long run.
3. supported (key) — skew-symmetric restriction: a 178-sequence taken as the prefix of a
   skew-symmetric 179-sequence is determined by 90 free bits; even sidelobes are forced to +-1
   (89 of them) so E = 178 + sum_{odd k}(C_k -+ 1)^2. Searching the 90-bit space directly
   (paired flips, delta = de_p + de_q + 8 a_p a_q <S_p,S_q> + k0 terms) gave E=2505 at 10 s and
   E=2473 at 5 s, clearly better than unconstrained tabu (2761). Self-test of the paired-delta
   formula passed (bad=0).
4. supported — ILS restart policy inside the family (best f-vector + 2-4 random free-bit flips)
   improves over random restarts.
5. open/killed — a 5 s unconstrained tabu polish seeded from the E=2297 solution found no
   improvement: at this point the solution is a deep local optimum; gains need orders of
   magnitude more compute.

Best file: /work/solution.txt (E=2297). Long run: ./skew 777 70 24 5 5 3000 out (70 s skew phase +
24 s unconstrained polish).
