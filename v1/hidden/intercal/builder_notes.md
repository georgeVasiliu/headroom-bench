# intercal — builder notes (do not show to solvers)
Instance: Latin square of order 20, maximise number of intercalates (2x2 subsquares).

(a) Greedy: baseline cyclic Z_20 = 100. Zero-temperature row-cycle-switch descent from cyclic, 20 s: 602.
    Product Z2^2 x Z5 = 300.
(b) SA with row/column cycle switches (ls.py, ICN=20, 240 s, 3.3M moves, from cyclic): **842**.
(c) Cleverer:
    - decomposition: SA on order 10 (80 s -> 105 intercalates), double it (Z2 x Q10: I = 100 + 8*I(Q10)) -> **940**;
      160 s SA polish at order 20 gives no gain (double.py). With the order-10 optimum (>=125, = D5) this route gives 1100.
    - Cayley table of the dihedral group D10 (intercalates of a group table = n^2 * #involutions / 4): **1100**
      (dihedral.py, best.txt). SA polish from it: no gain.
(d) Upper bound: n^2(n-1)/4 = 1900 (Heinrich-Wallis; attained only for n = 2^k).
(e) Judgment: good ladder 602 / 842 / 940 / 1100 and known room above. RISK: solvers who think "group table with many
    involutions" all land on exactly 1100 and cannot polish it. Order 14 was tried first and dropped: two SA seeds both
    gave exactly 391 (vs 385 for Z2 x Fano-quasigroup) - saturated.
(f) Tabulation: **OEIS A092237 lists a lower bound a(20) >= 1500** (E. Vatutin, "pine" Latin squares; exact values only
    for n <= 9). So the best-known value for this exact instance is published (as a bound, without me having the square);
    the optimum is unknown. I could not reproduce 1500 (did not try hard). A solver without web access cannot recall a
    20x20 square, but this means true headroom above 1100 is at least 400. If "must not be tabulated at all" is strict,
    move to n = 30 (table stops at 28) - verify.py only needs N changed (30^4/4 loop still < 0.3 s).
