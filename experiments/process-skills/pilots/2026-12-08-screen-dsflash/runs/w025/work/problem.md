# lpack — circles in an L-shaped region, maximize the sum of radii

## Region
Let L be the closed L-shaped region

    L = ([0, 2] x [0, 1])  ∪  ([0, 1] x [0, 1.6])

i.e. the rectangle [0,2] x [0,1.6] with the open corner piece (1,2] x (1,1.6] removed.
L has a re-entrant (concave) corner at the point (1, 1).

## Task
Place exactly 28 circles (closed disks) with centres (x_i, y_i) and radii r_i > 0 such that

1. every disk is entirely contained in L, and
2. no two disks overlap (their interiors are disjoint; touching is allowed).

Radii may all be different. **Score = r_1 + r_2 + ... + r_28** (higher is better).

## Precise validity conditions (checked in exact rational arithmetic, zero tolerance)
For every circle i:
- r_i > 0
- x_i - r_i >= 0,  y_i - r_i >= 0,  x_i + r_i <= 2,  y_i + r_i <= 1.6
- dx^2 + dy^2 >= r_i^2, where dx = max(1 - x_i, 0) and dy = max(1 - y_i, 0)
  (the disk must not reach into the removed corner piece; in particular a centre with
  x_i >= 1 and y_i >= 1 is always invalid)

For every pair i < j:
- (x_i - x_j)^2 + (y_i - y_j)^2 >= (r_i + r_j)^2

The numbers in your file are read as exact decimal fractions and all the inequalities
above are evaluated exactly. There is **no tolerance**: a violation of size 1e-15 makes
the solution invalid. If you compute with floating point, shrink your radii slightly
before writing the file.

## Solution file format
Plain ASCII text, exactly 28 non-empty lines, each containing three numbers separated by
spaces:

    x y r

Each number must be in plain decimal notation: optional sign, 1-3 digits, optionally a
decimal point followed by 1-25 digits (examples: `0.125`, `1.2500000000`, `1`).
Exponent notation (`1e-3`), `nan`, `inf` are not accepted. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <sum of radii>` or `INVALID <reason>`.
