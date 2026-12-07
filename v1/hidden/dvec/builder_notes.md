# dvec — builder notes (do not show to solvers)
Instance: permutation of 33 maximising the number of distinct vectors (j-i, p_j-p_i), max 528 (= Costas array of
order 33, whose existence is a well-known open problem; 32 and 33 are the smallest open orders).

(a) Greedy: baseline identity 32; random permutation ~415-423; first-improvement swap descent from random: 480.
(b) SA with swaps and incremental vector counts, 240 s (4.2M moves): **497**.
(c) Cleverer: Welch arrays g^(i+c) mod 31 (order 30, exactly Costas) + three single-point insertions by beam search:
    465/465 -> 494/496 -> **522/528** (constr.py, ~3 s; beam 400: still 522). Welch p=37 (order 36) with three
    deletions: 518. Lempel-Golomb over GF(32) + 3 insertions: 518. SA polish from 522: no gain. best.txt = 522.
(d) Upper bound: 528; reaching it would settle an open problem, so effectively <= 527.
(e) Judgment: clear gap between generic SA (497) and algebra+search (518-522), but RISK: coarse integers near the top;
    solvers who know Welch and do the insertion search will probably tie at 522 (or 518-522). Value depends on
    recalling Costas constructions - closer to the c45free failure mode than I would like, mitigated only by the fact
    that no construction gives order 33 directly.
(f) Tabulation: Costas array existence is tabulated (all orders <= 31 known, 32/33 open); I found no table of
    "maximum distinct vectors" for order 33.
