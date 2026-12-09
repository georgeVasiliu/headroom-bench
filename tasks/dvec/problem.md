# dvec — 33 points, one per row and column, with many distinct displacement vectors

## Definitions
Let p = (p_1, ..., p_33) be a permutation of {1, ..., 33}, and consider the 33 points
(i, p_i), i = 1, ..., 33, in the plane (exactly one point in every column and every row of
the 33 x 33 grid). For every pair i < j the **displacement vector** is

    d(i, j) = (j - i, p_j - p_i).

There are C(33,2) = 528 pairs i < j.

## Task
Find a permutation for which the number of distinct displacement vectors is as large as
possible.
**Score = |{ d(i, j) : 1 <= i < j <= 33 }|** (the number of different vectors among the 528;
between 32 and 528; higher is better).

## Solution file format
Plain ASCII text containing exactly 33 integers p_1, ..., p_33 separated by spaces and/or
line breaks, written with digits only. They must form a permutation of 1, ..., 33. File
size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of distinct vectors>` or
`INVALID <reason>`. All checks are done in exact integer arithmetic.
