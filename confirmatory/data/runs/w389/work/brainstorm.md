# intercal — Latin square order 20, maximize intercalates

Score = number of 2x2 Latin subsquares.

## Facts / theory I derived first
* Write row r as a permutation s_r: column -> symbol.  For rows r<r' the number of
  intercalates between them equals the number of 2-cycles of pi = s_{r'}^{-1} s_r.
  (pi(c1)=c2 and pi(c2)=c1  <=>  the two columns form an intercalate.)  So
      SCORE = sum over row pairs of #2-cycles(pi).
  Symmetrically one may sum over column pairs.
* pi is always fixed-point-free (two rows differ in every column), so per row pair
  #2-cycles <= n/2 = 10, and if it is 10 the pair is "perfect" (pi is a
  fixed-point-free involution).  Next possible value is 8 (parity: leftover points
  must lie on cycles of length >= 3, so 9 is impossible).
* A row with degree 3 in the "perfect pair" graph: the rows compatible with r0 are
  pairwise-commuting fpf involutions, i.e. an elementary abelian 2-group acting
  semiregularly, whose order divides n.  For n=20 that is <= 4, so every vertex of
  the perfect graph has degree <= 3 and at most 30 perfect pairs exist.
  Crude bound: 30*10 + 160*8 = 1580.
* Group tables: intercalates = (#order-2 elements) * (n/2)^2.  Z2^2 x Z5 gives
  3*100 = 300.  Z2^3 (n=8) gives 112 = n^2(n-1)/4 which is the absolute bound, and
  n=16 gives 960.  For n=20 the absolute bound 1900 is not attainable.
* Loop theory: if the square is the Cayley table of a loop with t involutions,
  SCORE = (t-1)*n^2/4 exactly (each non-identity involution v gives a
  fixed-point-free involution R_v and (n/2)^2 intercalates).  So more involutions
  in a loop => more intercalates.  n=20 with t=4 gives 300.
* Block/twisted product  L[(g,i)][(h,j)] = (g+h, i+j+f(g,h)), g in Z5, i in Z2^2,
  is Latin for ANY f and gives exactly 25 blocks x 12 = 300 (no cross-block
  intercalates because Z5 has no 2-torsion).
* Random Latin square of order 20 has ~90 intercalates.  Baseline file has 0.

## Ten approaches
1. **Simulated annealing on the Latin square with "cycle-swap" moves.**  Move:
   pick two rows r1,r2, decompose pi = s_{r2}^{-1}s_{r1} into cycles, swap the
   entries of the two rows on an arbitrary union of cycles.  This always preserves
   the Latin property (the symbol multisets of the two rows on that column set
   agree) and is a very rich move set.  Incremental scoring touches only the 38
   row pairs containing r1 or r2.  Add the transposed (two-column) version.
   *Cheapest, most general, easy to make fast in C.  Chosen.*
2. Randomised greedy construction row by row: each new row chosen to maximise
   2-cycles with previous rows subject to column constraints, with restarts.
   (Fast, but greedy is myopic and column constraints bite late.)
3. Loop search: look for a loop of order 20 with many involutions (score
   (t-1)*100).  Needs t>4 to beat 300; would be a nice structured win, but the
   number of involutions of a loop is heavily constrained.
4. Block constructions: n=20=4*5 blocks of size 4 (Klein, 12 each) + outer square
   of order 5 with I5 intercalates => 300 + 12*I5.  Also 2*10 and 10*2.  Needs
   max-I squares of orders 5 and 10 (themselves SA problems).
5. Isotopy/normalisation + exhaustive-ish search over a restricted family
   (e.g. squares of the form L(r,c) = a_r + b_c + f(r,c) with f small).
6. Hill climbing with exhaustive best-improvement over all (row pair, cycle
   subset) moves — too expensive (2^k subsets) but a sampled version is 1.
7. Min-conflicts / tabu search on the same move set (often better than SA for
   integer objectives with plateaus).
8. Large-neighbourhood: fix 18 rows, re-solve the last 2 rows optimally by a
   perfect-matching / assignment computation.  Attractive but a full assignment
   over 20! is too big; still, "re-pair two rows to maximise 2-cycles against the
   other 18" is a well defined small optimisation.
9. Evolutionary / population method: keep many Latin squares, recombine by taking
   a union of cycles from two parents.  More machinery, same move set as 1.
10. Derive an exact upper-bound argument + construction matching it (pure theory).
    Unlikely to be completed in budget; used only to guide the search.

## Plan
Implement (1) in C: fast incremental scorer + SA + tabu-ish restarts, starting
from the 300-point Z2^2xZ5 block square and from random isotopes; keep the best
square on disk at all times.  Use leftover time on (4) with SA-optimised outer
squares of order 5/10 and on (3).
