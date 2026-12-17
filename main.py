#!/usr/bin/env python3
"""Sum of divisors for up to 128 integers < 2^62.

Small-prime trial division, deterministic Miller-Rabin for 64-bit,
Brent Pollard rho, multiplicative sigma from the factorization,
duplicate cache. Reads /input/<id>.in, writes /output/<id>.out.
Hard semiprimes near 2^62 factor in well under a tenth of a second.
"""
import os, math, random
from collections import Counter

SMALL = []
_sieve = bytearray(b"\x01") * 1000
for i in range(2, 1000):
    if _sieve[i]:
        SMALL.append(i)
        _sieve[i*i::i] = b"\x00" * len(_sieve[i*i::i])

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def rho(n):
    if n % 2 == 0: return 2
    rng = random.Random(n)
    while True:
        y = rng.randrange(1, n); c = rng.randrange(1, n); m = 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r): y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n); k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g

def factor(n, out):
    if n == 1: return
    if is_prime(n):
        out.append(n); return
    d = rho(n)
    factor(d, out); factor(n // d, out)

def sigma(x):
    n = x; fac = []
    for p in SMALL:
        if p * p > n: break
        while n % p == 0:
            fac.append(p); n //= p
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in Counter(fac).items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total

def main():
    name = os.listdir("/input")[0]
    nums = list(map(int, open("/input/" + name, "rb").read().split()))
    cache = {}; lines = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    os.makedirs("/output", exist_ok=True)
    open("/output/" + name[:-2] + "out", "w").write("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()
