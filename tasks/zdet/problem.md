# zdet — largest determinant of a 23 x 23 zero-diagonal sign matrix

## Task
Construct a 23 x 23 matrix M with

- M[i][i] = 0 for every i (all 23 diagonal entries are zero), and
- M[i][j] in {-1, +1} for every i != j (all 506 off-diagonal entries are +1 or -1).

No symmetry is required. **Score = |det M|** (the absolute value of the determinant, an
integer; higher is better).

## Solution file format
Plain ASCII text, exactly 23 non-empty lines; line i contains the 23 entries of row i
separated by spaces. Allowed tokens: `0`, `1`, `+1`, `-1`. The token on the diagonal must be
`0`, every other token must be `1`, `+1` or `-1`. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <|det M|>` (an exact integer, computed with
exact integer arithmetic) or `INVALID <reason>`. A singular matrix is valid and scores 0.
