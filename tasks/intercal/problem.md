# intercal — a Latin square of order 20 with many intercalates

## Definitions
A **Latin square of order 20** is a 20 x 20 array L with entries from {0, 1, ..., 19} in
which every symbol occurs exactly once in every row and exactly once in every column.

An **intercalate** of L is a 2 x 2 Latin subsquare: a choice of two rows r1 < r2 and two
columns c1 < c2 such that

    L[r1][c1] = L[r2][c2]   and   L[r1][c2] = L[r2][c1].

## Task
Construct a Latin square of order 20 with as many intercalates as possible.
**Score = number of intercalates** (number of quadruples r1 < r2, c1 < c2 as above; higher
is better).

## Solution file format
Plain ASCII text, exactly 20 non-empty lines; line i contains the 20 entries of row i
separated by spaces, each an integer between 0 and 19 written with digits only. File size
at most 200000 bytes. An array that is not a Latin square is invalid.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of intercalates>` or
`INVALID <reason>`. All checks are done in exact integer arithmetic.
