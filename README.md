# Erdős Problem #363: two blocks of four, census to 4·10^8

## Claim (finite partial advance; not a solution of #363)

Among pairs of disjoint blocks of four consecutive positive integers
`[a, a+3]`, `[b, b+3]` with `1 ≤ a < b ≤ 4·10^8` and `b − a ≥ 4`, exactly
one pair has a perfect-square combined product: the blocks starting at
**33 and 1680**. This extends the verified census to 10^8 of David Balsa
(see Prior work) by a factor of 4; in particular there is no such pair
with second start in `(10^8, 4·10^8]`.

## Prior work and credit

- #363 asks whether there are only finitely many collections of disjoint
  intervals of size at least 4 whose combined product is a square. The
  general question was answered negatively for other block counts
  (Ulas 2005; Bauer–Bennett 2007; Bennett–van Luijk 2012); this package
  concerns only the two-block, length-four case and proves no finiteness
  statement.
- The pair (33, 1680) itself is not new: it is the exceptional case in
  Luca and Walsh (2007), as cited by Balsa's repository.
- **David Balsa** (`davidbp87-droid/erdos-363-two-block-square-products`,
  commit 965c94c; Erdős Problem a Day submission `hqt2g7`, VERIFIED
  2026-12-27) computed the exact census to 10^8: exactly one pair,
  (33, 1680). Our census reproduces that result at 10^8 as a positive
  control (74 s, 4 threads) and the new content is the range
  `(10^8, 4·10^8]`.

## Novelty check (2026-12-29)

Checked before computing: Erdős Problem a Day submission `hqt2g7`;
web/GitHub search for an Erdős #363 two-block census beyond 10^8 (only
Balsa's repository located). Absence of a located source is not proof
none exists; no priority claim is made. Re-checked before submission.

## Method and exactness

`census363.c` (own implementation, written for this package). For each
integer `n`, `h(n)` is the XOR of `splitmix64(p)` over primes `p`
occurring to an odd power in `n`, computed by segmented factorisation
with primes `≤ √(N+3)` (the remaining cofactor is 1 or prime). For a
block start `x`, `H(x) = h(x)^h(x+1)^h(x+2)^h(x+3)`. Two blocks have
square combined product iff they have the same squarefree kernel, which
implies equal `H`; so every genuine pair is among the equal-`H`
candidate pairs, and **each candidate pair is rechecked exactly** by
trial-division factorisation of all eight integers. Fingerprint
collisions can only add candidates that the exact recheck rejects; they
cannot hide a pair, so the census is deterministic, not probabilistic.
Block hashes are bucketed to temporary files (64 buckets per thread,
≈4.8 GB total at `N = 4·10^8`, deleted as they are processed) and each
bucket is sorted in memory.

`verify363.py` is independent of the census code: it checks the pair
(33, 1680) exactly from the definition, rejects five perturbed pairs,
detects a planted duplicate kernel (start 100 forced to block 33's
kernel must be reported as the pair (33, 100)),
runs a brute-force exact-kernel census to 10^6 in pure Python (only pair:
33, 1680), and checks `results.txt` consistency.

## Reproduce

    gcc -O3 -march=native -fopenmp -o census363 census363.c -lm
    OMP_NUM_THREADS=4 ./census363 400000000
    python3 verify363.py

The 4·10^8 run and the 10^8 control timing are recorded in
`results.txt`. Without OpenMP it also builds and runs, slower.
Not peer reviewed. MIT licence.

## AI assistance

The search, computation and code were produced with AI assistance
(Muse, Meta), declared here and in the submission.
