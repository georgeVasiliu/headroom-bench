# Ledger — snake in Z7 x Z8 x Z9 torus (504 vertices)

## Facts
- Inserting a vertex between two adjacent path vertices is illegal (u,v adjacent => chord).
  So legal growth = append vertex w adjacent to exactly one endpoint with cnt[w]==1.
- Removing a middle vertex splits the path => moves must be ILS/LNS style.
- Counting bound: sum over v in S of (6-deg_S v) = 4m+2 outside-neighbour incidences, each
  outside vertex touches <=6 of S  =>  m + (4m+2)/6 <= 504  =>  m <= 302.

## Beliefs
- B1 greedy alone: ~184. [supported: best.txt=184]
- B2 tail-truncation ILS: only 184->189. [killed: snake2 gave 189]
- B3 detour move (replace p[j] by the other common neighbour of p[j-1],p[j+1]) is a strong
      neutral move. [supported: helps but alone weak]
- B4 k-opt reroute (DFS replace segment p[i..i+k-1] by a longer induced path) is the strongest
      single move. [supported: 189 -> 198/199]
- B5 layer constructions (2D snakes per z-layer, adjacent layers nearly disjoint) cannot exceed
      ~200-240: two dense 2D snakes in one 7x8/8x9 torus always conflict, and the complement of a
      dense 2D snake is very poorly connected. [supported by analysis]
- B6 true optimum is probably in 200-230. Multiple seeds converge to 199. [open]

## Result
best3.txt / solution.txt = 199 vertices, verified.
