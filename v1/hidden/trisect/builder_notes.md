# trisect — builder notes (not for solvers)

## Why this instance
Family: largest subset of a grid avoiding a forbidden pattern / linear equation.
Shift: the forbidden equation is the non-symmetric invariant equation x + 2y = 3z (a point at
one third of a segment) instead of the standard midpoint/3-AP (x + y = 2z), collinear triples,
isosceles triangles or corners; it is posed in the 2-dimensional grid [0,22]^2 (23 is prime
and not a power of 3, so no clean base-3 self-similar structure fits exactly).
The equation has a mod-3 structure (P ≡ Q mod 3 coordinatewise is necessary for a violation)
which gives room for structural ideas beyond blind search.

## What I checked
- Web search for sets avoiding x+2y=3z in grids / tables: nothing for the 2-D grid. Related
  1-D literature is about x+y=3z (https://arxiv.org/pdf/1201.0630 , https://arxiv.org/pdf/1211.3341)
  and 3-free sets (https://www.cs.umd.edu/~kruskal/papers/threefree.pdf ,
  https://www.cs.umd.edu/users/gasarch/papers/3apI.pdf); OEIS hit was for a different pattern
  (https://oeis.org/A271907). I did not find an OEIS sequence for this 2-D problem; I did not
  search OEIS exhaustively for the 1-D "no x+2y=3z" sequence (one may well exist, but it would
  not give the 23x23 grid value).
- No table of values for this instance found. Optimum unknown.

## Bounds
No non-trivial upper bound known to me (trivial: 529). Since the equation is translation
invariant with 3 variables, density -> 0 as the grid grows (Roth-type), but that says nothing
useful at N = 23.

## Verification
Exact integers; O(|S|^2) loop over ordered pairs (P,Q) checking whether (P+2Q)/3 is a set
member; cross-checked against a brute-force triple enumeration on 300 random small sets.

## Scores (all confirmed with verify.py)
- baseline (the 3x3 block {0,1,2}^2; no two points congruent mod 3): 9
- greedy (_builder/greedy.py: row-major scan, add a point when it keeps the set valid): 96
- plain random-restart local search (_builder/ls.py: random maximal set, remove 1-4 random
  points, refill in random order, accept if not smaller, restart after 150 stalls):

  | seed | 30 CPU-s | 240 CPU-s |
  |------|----------|-----------|
  | 1    | 102      | 105       |
  | 2    | 103      | 104       |
  | 3    | 103      | 104       |

## Headroom judgment
Headroom exists and is demonstrated: a somewhat better search (_builder/probe_swap.py:
add / 1-for-1 swap walk with plateau moves and a short tabu) reached 109 (seed 1) and 104
(seed 2) in only 60 CPU-s, so 109 > 105 is on the table without any structural insight.
I do not know how far above 109 the optimum is. I did not find a structured (algebraic)
construction that beats search; whether one exists at this size is open to me. Weak points:
scores are small integers, so resolution is about 1 point in 105 (~1 %); the plain LS seeds
are close together (104-105).
