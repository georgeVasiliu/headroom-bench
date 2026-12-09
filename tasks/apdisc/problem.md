# apdisc — a +-1 sequence of length 650 with small sums along homogeneous progressions

## Definitions
Let x = (x_1, ..., x_650) be a sequence with every x_i in {+1, -1}. For integers d >= 1 and
m >= 1 with m * d <= 650 define the partial sum along the multiples of d

    S(d, m) = x_d + x_{2d} + x_{3d} + ... + x_{md} .

(There are 4321 such pairs (d, m).) The **energy** of the sequence is

    E = sum over all pairs (d, m) with d >= 1, m >= 1, m * d <= 650 of  S(d, m)^2 .

E is a positive integer (the pair d = 1, m = 1 alone contributes 1).

## Task
Find a sequence with energy E as small as possible.

**Score = floor( 10^9 / E )** (an integer; higher is better).

## Solution file format
Plain ASCII text containing exactly 650 symbols, each `+` (for +1) or `-` (for -1), in the
order x_1, ..., x_650. Spaces, tabs and line breaks may be inserted anywhere and are
ignored; no other characters are allowed. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
