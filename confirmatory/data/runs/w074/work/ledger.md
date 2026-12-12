# Ledger

B1: random +-1 has E ~ 97000-350000; search must beat it a lot. [supported: random draw E=96883, SA reached 10131 in 8 s]
B2: plain single-flip SA with incremental energy suffices. [killed: SA plateaued ~10100; adding a 2-flip (pair) steepest-descent polish on every candidate dropped 8695 -> 7699 at once]
B3: per-d lower bound sum_d ceil(floor(650/d)/2)=2383 is far from achievable (tension between d and 2d). [supported: best found 5427, slack 3044]
B4: multiplicative / 2-adic structured sequences (Liouville, Thue-Morse, period-doubling) are good. [killed: Liouville 148043, Thue-Morse 1147767, period-doubling 12292179 - all worse than random]
B5: 3-flip moves add value on top of 1+2-flip local optima. [killed: exact 3-opt scan found no improving triple on the 7699 and 5447 optima]
B6: iterated local search (kick + 1-opt + 2-opt descent) beats annealing per CPU-second. [supported: 7699 -> 5991 in 8 s, -> 5447 in 110 s]

Key formulas used: E(x) = sum_p S_p^2; flip set T delta = sum_{a in T} dE_a + sum_{a<b} 8 x_a x_b |L_a cap L_b|,
with |L_a cap L_b| = sum_{d | gcd(a,b)} max(0, 650/d - max(a/d,b/d) + 1) (precomputed as an int16 matrix).
