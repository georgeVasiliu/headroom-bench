# patcount — a permutation of length 22 containing many patterns of length 8

## Definitions
Let p = (p_1, ..., p_22) be a permutation of {1, ..., 22}. For positions
i_1 < i_2 < ... < i_8, the **pattern** of the subsequence (p_{i_1}, ..., p_{i_8}) is the
unique permutation q of {1, ..., 8} that is order-isomorphic to it, i.e.

    q_s < q_t   if and only if   p_{i_s} < p_{i_t}     for all s, t.

p **contains** a permutation q of {1, ..., 8} if q is the pattern of at least one of the
C(22,8) = 319770 length-8 subsequences of p. There are 8! = 40320 permutations of
{1, ..., 8}.

## Task
Find a permutation p of {1, ..., 22} that contains as many different permutations of
{1, ..., 8} as possible.
**Score = number of distinct patterns of length 8 contained in p** (between 1 and 40320;
higher is better).

## Solution file format
Plain ASCII text containing exactly 22 integers p_1, ..., p_22 separated by spaces and/or
line breaks, written with digits only. They must form a permutation of 1, ..., 22. File
size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of distinct patterns>` or
`INVALID <reason>`. All checks are done in exact integer arithmetic (the check takes about
half a second).
