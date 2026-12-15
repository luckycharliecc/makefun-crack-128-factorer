"""Fastest factorer for up to 128 integers below 2^62.

Plan, tuned against the brief's mix (many small-factor numbers, a few
hard semiprimes, primes of every size, pseudoprimes that fool weak
tests):

1. Trial-divide by the primes below 1000, stopping as soon as p*p
   passes what is left. This strips smooth numbers, repeated small
   factors and small-times-large products almost for free.
2. A Miller-Rabin test with the seven bases known to decide every
   number below 2^64, so primes and strong pseudoprimes are settled
   exactly, never guessed.
3. Pollard's rho with Brent's cycle search and a batched gcd every
   128 steps for whatever composite remains; a perfect-square check
   first, since prime squares are in the mix and rho is slow on them.

Deterministic: fixed polynomial constants, no randomness, so two runs
write identical bytes. Reads the one file in /input, writes one line
of space-separated prime factors per number to /output/<id>.out.
"""

import os
from math import gcd, isqrt

# Primes below 1000, by a tiny sieve at import (168 primes, ~free).
def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


SMALL = _primes_below(1000)

# The seven bases that decide primality for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """One nontrivial factor of composite n, Brent's variant."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    for p in SMALL:
        if p * p > n:
            # Trial division exhausted: what is left is prime.
            if n > 1:
                out.append(n)
            return
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            return
    if n == 1:
        return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def solve(data):
    nums = [int(tok) for tok in data.split()]
    if not nums:
        return ""
    count = nums[0]
    lines = []
    for x in nums[1 : 1 + count]:
        factors = []
        factor(x, factors)
        factors.sort()
        lines.append(" ".join(map(str, factors)))
    return "\n".join(lines) + "\n"


def main():
    in_dir = "/input"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join("/output", out_name), "w") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
