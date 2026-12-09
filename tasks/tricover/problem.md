# tricover — a 31 x 16 ternary array covering many value triples

## Definitions
Let M be an array with 31 rows and 16 columns whose entries are in {0, 1, 2}.

For three columns i < j < l and three values (a, b, c) in {0,1,2}^3, the combination
(i, j, l; a, b, c) is **covered** by M if some row r has

    M[r][i] = a,   M[r][j] = b,   M[r][l] = c.

There are C(16,3) * 27 = 560 * 27 = 15120 combinations in total. For a fixed column triple
at most 27 combinations can be covered (and at most 31, the number of rows, anyway).

## Task
Construct M so that as many combinations as possible are covered.
**Score = number of covered combinations** = the sum, over all 560 column triples
i < j < l, of the number of distinct triples (M[r][i], M[r][j], M[r][l]) occurring among
the 31 rows (higher is better).

## Solution file format
Plain ASCII text, exactly 31 non-empty lines; each line contains 16 entries separated by
spaces, each entry one of the tokens `0`, `1`, `2`. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of covered combinations>` or
`INVALID <reason>`. All checks are done in exact integer arithmetic.
