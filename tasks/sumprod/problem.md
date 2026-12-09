# sumprod — a set of 100 integers with few sums and few products

## Definitions
For a finite set A of positive integers let

    A + A = { a + b : a, b in A }        A * A = { a * b : a, b in A }

(a = b is allowed in both, so 2a and a^2 are included for every a in A). Both are sets:
equal values are counted once.

## Task
Choose a set A of exactly 100 pairwise distinct integers, each between 1 and 10^9
inclusive, such that |A + A| + |A * A| is as small as possible.

**Score = 10100 - |A + A| - |A * A|** (an integer; higher is better).

## Solution file format
Plain ASCII text, exactly 100 non-empty lines, one integer per line, written with digits
only (no sign, no decimal point, at most 10 digits). All 100 values must be different and
lie in [1, 1000000000]. The order of the lines does not matter. File size at most 200000
bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
