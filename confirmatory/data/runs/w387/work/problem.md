# snake — longest induced path in the 7 x 8 x 9 torus grid

## Definitions
Let G be the graph whose vertices are the 504 triples (x, y, z) with

    0 <= x <= 6,   0 <= y <= 7,   0 <= z <= 8,

where two vertices are adjacent if and only if they agree in two coordinates and differ by
exactly 1 in the remaining coordinate, taken cyclically: x is taken modulo 7, y modulo 8,
z modulo 9 (so, for example, (6, 3, 0) is adjacent to (0, 3, 0), and (2, 3, 0) is adjacent
to (2, 3, 8)). Every vertex has exactly 6 neighbours.

An **induced path** is a sequence v_1, v_2, ..., v_m of pairwise distinct vertices such
that v_i and v_j are adjacent **if and only if** |i - j| = 1. In other words, consecutive
vertices are adjacent, and no two non-consecutive vertices of the sequence are adjacent
(no chords; in particular v_1 and v_m are not adjacent when m >= 3).

## Task
Find an induced path in G with as many vertices as possible.
**Score = m** (the number of vertices of the path; higher is better).

## Solution file format
Plain ASCII text, one vertex per non-empty line, in path order, as three integers
separated by spaces:

    x y z

written with digits only (no sign). At least one vertex is required. File size at most
200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of vertices>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
