# Brainstorm: packing 315 copies of the heptomino P into 47x47

Board area 2209 = 7*315 + 4, so the absolute upper bound is **315 copies** (4 cells
must stay uncovered). Goal: find 315, else as close as possible.

Piece: `X.X / XXX / X.. / X..` (7 cells, 3 wide 4 tall), 8 orientations allowed.

## 10 approaches

1. **Exact-cover DFS, "first empty cell" heuristic, exactly 4 holes.**
   Scan row-major for the first cell that is neither covered nor a hole; try every
   orientation/translation covering it; optionally declare it a hole (at most 4).
   Invariant E - h_remaining ≡ 0 (mod 7) holds automatically; prune with
   "sum over connected components of (size mod 7) == h_remaining".
   Depth 315, but the first-empty-cell rule keeps branching tiny if a tiling exists.

2. **Same DFS with randomized orientation order + restarts** (random seed per run,
   node limit per run). Cheap diversification if plain DFS thrashes.

3. **Simulated annealing / local search** on a placement set: energy = #uncovered
   cells + #overlaps; moves = add/remove/shift a piece. Good at getting 310-314
   even if 315 is impossible.

4. **Periodic (lattice) tiling + boundary repair.** Find a tiling of the plane by P
   with a small period, cut the 47x47 window, count defects, patch the border by a
   small exact search. Elegant, gives structure; 47 is coprime-ish to nice periods
   so the border is the hard part.

5. **Rectangle decomposition.** Search which small rectangles (a x b, 7 | a*b) are
   tileable by P, then partition 47x47 minus 4 cells into such rectangles. Needs a
   clean dissection of 47x47; 47 is prime, awkward.

6. **DLX / Algorithm X with 4 dummy "hole" rows** (secondary columns for holes).
   Classic exact cover; 315 rows chosen. Same search as (1) but without the smart
   cell ordering -> slower.

7. **Greedy placement + k-opt repair.** Fill greedily with a good heuristic, then
   repeatedly delete all pieces touching a small window and re-solve that window
   exactly (DFS on <= 40 cells). Iterate to a fixed point.

8. **Large-neighbourhood search (ruin & recreate).** Remove a random connected
   blob of ~10-20 pieces, re-tile that blob's cell set (plus its 4 holes budget)
   optimally with the DFS. Monotone improvement, easy to keep best-so-far on disk.

9. **Row-profile DP / transfer matrix** over 47-wide strips. State = profile of the
   last 3 rows, too large in theory (2^47-ish) but with reachability pruning maybe
   workable; more useful as a *proof* tool than as a constructor.

10. **Hybrid: DFS for the bulk, SA/LNS for the last few cells.** Run (1) with a node
    budget; if it dies, fall back to (3)/(8) which never gets stuck, and use any
    partial structure from (1) as the seed.

## Choice
Start with **(1)** (plus (2) restarts and the component pruning) in C: it is the only
approach that can realistically hit the optimum 315, it is fast, and it saves every
improvement to disk. If it stalls below 315, use **(8) LNS / (3) SA** on the best
solution found, and finally patch the last cells by hand-designed patterns if needed.
