# sumprod — builder notes (do not show to solvers)
Instance: 100 distinct integers in [1,1e9], minimise C = |A+A|+|A*A|; score = 10100 - C.
All runs single-thread Python, CPU-seconds by time.process_time.

(a) Greedy: baseline {1..100}: C=3105, score 6995. Incremental greedy (start {1}, repeatedly add the integer <=600
    with least cost increase): C=1656, **score 8444** (_gen/greedy.py).
(b) Straightforward SA (random start in [1,400], replace-one-element moves, incremental counters, 240 s, 2.4M moves):
    C=1685, **score 8415** (ls.py rand 1 240 400). 60 s run: C=1681. So generic SA ~ greedy.
(c) Cleverer: seed = first 100 P-smooth numbers, SA restricted to P-smooth candidates <= 3000.
    P=11: seed C=1581 -> **C=1549, score 8551** (ls.py smooth; reached with seed 1 @240 s AND seed 3 @60 s; unrestricted
    polish and 13-smooth-candidate polish from it both stay at 1549). P=7: 1608->1588. P=13: 1658->1613. P=23: ->1679.
    "n * lpf(n)^alpha" orderings (alpha .6/1/1.5): 1757/1613/1620. Best file: best.txt (8551).
(d) Upper bound on score: |A+A| >= 199 and |A*A| >= 199 give score <= 9702 (far from attainable; sum-product phenomenon).
(e) Judgment: real gap between generic search (8415-8444) and the smooth-number seed (8551), fine-grained scale.
    RISK: 1549 looks like a strong attractor - every solver that seeds with 11-smooth numbers and polishes may land on
    exactly 8551. I could not beat it; headroom above 8551 is undemonstrated. Expect 2-3 tiers, with ties in the top tier.
    Earlier N=44 version was useless: plain SA from random hit "first 44 7-smooth numbers" (C=467) every time; that is
    why N was raised to 100.
(f) Untabulated check: literature (arXiv 2307.06874 and sequel) determines min max(|A+A|,|AA|) only for k<=9; OEIS A263995
    is |A+A ∪ A*A| for {1..n} only. Nothing found for min |A+A|+|A*A| at n=100.
