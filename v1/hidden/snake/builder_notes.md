# snake — builder notes (do not show to solvers)
Instance: longest induced path in the torus grid graph Z7 x Z8 x Z9 (504 vertices, 6-regular).

(a) Greedy: random self-avoiding induced walk grown at both ends, best of ~40k restarts in 5 s: 162
    (167 with a "block fewest free vertices" tie-break).
(b) Local search (truncate an end by a random amount, regrow, accept if not shorter; 240 s, 6M moves): **187**
    (183 with the smart heuristic). Already at 187 after 10 s - it stalls.
(c) Cleverer: symmetry via covering. Quotient by the translation subgroup <(0,4,3)> (order 6, quotient 7x4x3 torus,
    84 vertices). An induced cycle of length L in the quotient with non-trivial winding lifts to one induced cycle of
    length 6L in G; drop one vertex. Same LS in the quotient finds L=37 -> **221** in 8 s (quot.py; 240 s: still 221).
    <(0,0,3)> gives 215, <(0,4,0)> 183. LS polish of the 221 path in G: no gain. best.txt = 221.
(d) Upper bound: edge counting 4|P|+2 <= 6(504-|P|) gives |P| <= 302. True optimum unknown.
(e) Judgment: clear gap (187 vs 221) between plain search and symmetry-reduced search. RISK: headroom source is again
    "use symmetry", and symmetric solvers may tie at exactly 221 (I got 221 twice). Whether an exhaustive search in the
    84-vertex quotient gives 38+ (227+) is untested.
(f) Untabulated: snake-in-the-box tables are for hypercubes; 2D grid induced paths are OEIS A331968. Nothing found for
    mixed-modulus 3D tori (not searched exhaustively; one web search round only for the batch).
