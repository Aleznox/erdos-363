#!/usr/bin/env python3
"""Independent verifier for the Erdős #363 two-block census package.

Checks, from the definitions only (stdlib):
1. The claimed pair (33, 1680): disjoint blocks of four, combined product
   is an exact perfect square.
2. A brute-force census to 10^6 by exact squarefree kernels (segmented
   factorisation in pure Python, no fingerprints): the only pair of
   disjoint length-4 blocks with second start <= 10^6 and square product
   is (33, 1680).  This reproduces the known frontier behaviour well
   inside David Balsa's verified range (10^8).
3. Sensitivity controls: perturbed pairs are rejected, and the kernel
   census detects a planted duplicate kernel.
4. results.txt consistency: it claims N = 400,000,000 and exactly the
   pair (33, 1680).
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def kernel_of_block(x):
    """Squarefree kernel of x(x+1)(x+2)(x+3), by trial division."""
    parity = {}
    for n in range(x, x + 4):
        m, p = n, 2
        while p * p <= m:
            while m % p == 0:
                parity[p] = parity.get(p, 0) ^ 1
                m //= p
            p += 1 if p == 2 else 2
        if m > 1:
            parity[m] = parity.get(m, 0) ^ 1
    k = 1
    for p, e in parity.items():
        if e:
            k *= p
    return k


def is_square_pair(a, b):
    if b - a < 4:
        return False
    prod = 1
    for x in (a, b):
        for i in range(4):
            prod *= x + i
    r = math.isqrt(prod)
    return r * r == prod


def brute_census(N, planted=None):
    """Exact kernels for all starts <= N via segmented factorisation.

    planted, if given, maps a start x to a kernel value to use instead
    of x's true block kernel (sensitivity control only).
    """
    # squarefree kernel s(n) for n <= N+3
    rem = list(range(N + 4))
    ker = [1] * (N + 4)
    lim = int(math.isqrt(N + 3)) + 1
    sieve = [True] * (lim + 1)
    for p in range(2, lim + 1):
        if not sieve[p]:
            continue
        for j in range(p * p, lim + 1, p):
            sieve[j] = False
        for m in range(p, N + 4, p):
            e = 0
            while rem[m] % p == 0:
                rem[m] //= p
                e ^= 1
            if e:
                ker[m] *= p
    for n in range(2, N + 4):
        if rem[n] > 1:
            ker[n] *= rem[n]
    seen = {}
    pairs = []
    for x in range(1, N + 1):
        # block kernel: combine s(x..x+3) with gcd reduction
        k = 1
        for i in range(4):
            s = ker[x + i]
            g = math.gcd(k, s)
            k = k // g * (s // g)
        if planted and x in planted:
            k = planted[x]
        if k in seen:
            for a in seen[k]:
                if x - a >= 4:
                    pairs.append((a, x))
            seen[k].append(x)
        else:
            seen[k] = [x]
    return pairs


def main():
    # 1. claimed pair, exact
    assert is_square_pair(33, 1680), "33/1680 must give a square product"
    assert kernel_of_block(33) == kernel_of_block(1680)
    print("pair (33, 1680): disjoint, product is an exact square, "
          f"common kernel {kernel_of_block(33)}")

    # 3. sensitivity controls
    for bad in [(33, 1681), (32, 1680), (33, 1679), (34, 1680), (33, 36)]:
        assert not is_square_pair(*bad), f"perturbed pair {bad} must fail"
    print("sensitivity: 5 perturbed pairs correctly rejected")
    # Planted-duplicate control: forcing start 100 to carry the kernel
    # of block 33 must make the census report the pair (33, 100); with
    # no plant, the census to 100 reports nothing.  This fails if the
    # duplicate-kernel detection is broken.
    assert brute_census(100) == []
    planted_pairs = brute_census(100, planted={100: kernel_of_block(33)})
    assert planted_pairs == [(33, 100)], planted_pairs
    print("sensitivity: planted duplicate kernel at start 100 "
          "correctly detected as pair (33, 100)")

    # 2. brute-force census to 10^6
    pairs = brute_census(10**6)
    assert pairs == [(33, 1680)], f"brute census to 1e6 gave {pairs}"
    print("brute-force exact census to 10^6: only pair is (33, 1680)")

    # 4. results.txt consistency
    with open(os.path.join(HERE, "results.txt")) as f:
        text = f.read()
    assert "N=400000000" in text, "results.txt must claim N=400000000"
    assert "PAIR 33 1680" in text
    assert "genuine_pairs=1" in text
    print("results.txt: N=400000000, exactly one genuine pair (33, 1680)")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
