# trisect — largest trisection-free subset of the 23 x 23 grid

## Definitions
Let G = {0, 1, ..., 22} x {0, 1, ..., 22} (529 integer points).

A subset S of G is called **trisection-free** if there are no three pairwise distinct
points P, Q, R in S with

    P + 2Q = 3R        (coordinate-wise: P.x + 2 Q.x = 3 R.x and P.y + 2 Q.y = 3 R.y)

Equivalently: no point R of S lies on the segment between two other points P, Q of S at
exactly one third of the way from Q to P (R = Q + (P - Q)/3).
Note that the roles of P and Q are not symmetric; both orderings of every pair are forbidden
configurations, i.e. for distinct P, Q in S neither (P + 2Q)/3 nor (2P + Q)/3 may be in S.

## Task
Find a trisection-free subset S of G that is as large as possible.
**Score = |S|** (higher is better).

## Solution file format
Plain ASCII text, one point per non-empty line, two integers separated by a space:

    a b

with 0 <= a <= 22 and 0 <= b <= 22, written with digits only (no sign, no decimal point).
Every point may appear at most once (a repeated point makes the file invalid). At least one
point is required. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of points>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
