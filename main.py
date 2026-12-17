#!/usr/bin/env python3
"""Sigma(X) for up to 128 integers below 2^62, built for CPU time.

Pipeline per number: strip small prime factors by trial division,
decide primality of the remainder with the deterministic seven-base
Miller-Rabin set for 64-bit integers, split stubborn composites with
Brent's Pollard rho (fresh polynomial constant whenever a cycle closes
without a factor), then multiply the geometric series of each prime
power.  Repeated inputs are answered from a cache.
"""
import os
from math import gcd
from random import Random

# Primes below 1000, sieved once at import: cheap insurance that most
# smooth inputs never reach Miller-Rabin or rho at all.
def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i, keep in enumerate(sieve) if keep]

SMALL = _small_primes()
# Deterministic for every n < 2^64 (Jaeschke / Sorenson-Webster set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
RNG = Random(20261217)


def is_prime(n):
    """Exact primality for 64-bit n."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def brent_factor(n):
    """One nontrivial factor of composite n via Brent's rho."""
    if n % 2 == 0:
        return 2
    while True:
        y = RNG.randrange(1, n)
        c = RNG.randrange(1, n)
        # Wider gcd batching: one gcd per 256 steps measured faster on
        # hard semiprimes, and the replay block stays short.
        m = 256
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Batch overshot: replay the last block step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        # Cycle closed with no factor: retry with a new polynomial.


def collect(n, bag):
    """Append every prime factor of n (with multiplicity) to bag."""
    if n == 1:
        return
    if is_prime(n):
        bag.append(n)
        return
    d = brent_factor(n)
    collect(d, bag)
    collect(n // d, bag)


def sigma(x):
    """Sum of all positive divisors of x."""
    rest = x
    total = 1
    for p in SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            term = 1
            power = 1
            while rest % p == 0:
                rest //= p
                power *= p
                term += power
            total *= term
            if rest == 1:
                return total
    if rest == 1:
        return total
    if is_prime(rest):
        return total * (rest + 1)
    bag = []
    collect(rest, bag)
    bag.sort()
    run_prime = bag[0]
    term = 1
    power = 1
    for p in bag:
        if p == run_prime:
            power *= p
            term += power
        else:
            total *= term
            run_prime = p
            power = p
            term = 1 + p
    return total * term


def solve(data):
    nums = [int(tok) for tok in data.split()]
    if not nums:
        return ""
    count, values = nums[0], nums[1:1 + nums[0]]
    cache = {}
    out = []
    for v in values:
        hit = cache.get(v)
        if hit is None:
            hit = str(sigma(v))
            cache[v] = hit
        out.append(hit)
    return "\n".join(out) + "\n"


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name)) as fh:
                answer = solve(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(answer)
    else:
        import sys
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
