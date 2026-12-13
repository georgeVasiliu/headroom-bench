# Ledger (final)

B1: good solutions are well above 100.  -> supported (final 211).
B2: "each x-line (C7) holds at most 3 path vertices, so m<=216". -> KILLED.
    Counter-evidence: the 208-vertex solution had x-lines with 4 and 5 vertices.
    Reason: S ∩ (x-line) induces a subgraph of C7, which is a linear forest, but a linear
    forest on a cycle can have up to n-1 vertices (a long run), not n/2. So no useful
    216 bound exists; the real bound is the weak counting bound m <= 302
    (4m+2 = E(S,T) <= 6(504-m)).
B3: ILS = (ruin a segment / truncate one end) + bounded randomized-Warnsdorff DFS regrow
    at both ends reaches near-optimal values. -> supported: 174 (single greedy) -> 203
    within 0.3 s, 208 at 25 s, 211 at 44 s.
B4: plain randomized greedy from scratch is much worse than ILS. -> supported (174 vs 211).
B5: end-extension-maximal paths are not maximal w.r.t. "insert u between two consecutive
    path vertices" (cnt[u]==2 with consecutive S-neighbours). -> KILLED for the 208/211
    solutions: adding this move (plus re-extension) improved nothing, so those optima are
    already closed under insertion.
B6: big DFS budgets (20k-170k nodes) or short-stub ruins beat the default mix. -> KILLED
    (both profiles failed to improve 208 in 20 s each).

Final: solution.txt = 211 vertices, verified SCORE 211.
