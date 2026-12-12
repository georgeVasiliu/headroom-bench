# Ledger — acorr n=178 (final)

Score = 15842000000 / E  (score = 10^6 * merit factor F, F = 178^2/(2E)).
Final: E = 2513, F = 6.304, score 6,304,019.

| # | Belief | Status | Evidence |
|---|--------|--------|----------|
| B1 | Good metaheuristics reach F ~ 8-9 (E ~ 1760-1980) | open/unreached | my searches plateau at F≈5.5-6.3 |
| B2 | Random-restart tabu / tau-EO is enough | KILLED | random-start tabu E=2865, EO E=2857; truncated Legendre window E=2657 beats both |
| B3 | Structured algebraic seeds matter a lot | SUPPORTED | descent over 45k Legendre/m-sequence windows -> E=2513 (vs 2865 random-restart) |
| B4 | ILS with 2-6 flips + steepest descent from a pool of the best structured seeds improves further | KILLED | 556k ILS iterations, best stayed at 2513 |
| B5 | Tabu tenure 10-20 intensifies good seeds | KILLED | 8.3M tabu steps on top 1500 seeds: no improvement over 2513 |

Final answer: length-178 window of the p=179 Legendre sequence (or a Legendre/m-sequence
window) locally optimised by steepest descent, E=2513.
