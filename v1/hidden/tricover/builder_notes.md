# tricover — builder notes (do not show to solvers)
Instance: 31 x 16 array over {0,1,2}; score = number of covered (column triple, value triple) pairs, max 15120.

(a) Greedy: random array ~10380. Row-by-row greedy (each new row coordinate-ascended on newly covered combos): 12250.
(b) SA (single-cell changes, bitmask incremental scoring, 240 s, 4.3M moves, random start): **12652**.
(c) Cleverer: 27 rows = all of F_3^3, 13 columns = the 13 points of PG(2,3) as linear forms (non-collinear column
    triples are covered 27/27), remaining 3 columns and 4 rows random, then the same SA at lower temperature:
    start 12470 -> **13150** (ls.py lin, 240 s). best.txt = 13150.
(d) Upper bound: 15120 trivially (each triple <= 27). Not attainable: an OA of strength 3 with 27 runs has <= 4 ternary
    columns; no sharper bound computed.
(e) Judgment: good. Fine-grained (hundreds of distinct values between tiers), 500-point gap between generic SA and
    algebra+SA, and the algebraic seed is not a complete answer (parameters 31/16 deliberately do not match 27/13), so
    ties are unlikely. Headroom above 13150 unexplored (other seeds: caps in PG(3,3), nonlinear extra columns).
(f) Untabulated: covering-array tables give minimal N for full coverage (CAN(3,16,3) is well above 31); partial coverage
    counts for fixed N are not tabulated anywhere I know of.
