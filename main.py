"""Crack 128 Big Numbers: fastest Python factorer.

Reads /input/<id>.in (N then N integers, each 2 <= X < 2^62) and writes
the prime factors of each X, non-decreasing, space separated, one line
per X to /output/<id>.out. Falls back to stdin/stdout when /input has
no .in file (the brief's public sample check).

Method, tuned for CPython where C-implemented gcd/pow beat Python loops:
  1. Primorial-gcd screening: one gcd per chunk of small primes (all
     primes below 1000, chunked so each product fits in 62 bits)
     strips every small factor without a Python trial-division loop.
  2. Deterministic Miller-Rabin for < 2^64 (Sinclair's 7 bases, with
     smaller proven base sets below 4.76e9 and 1.16e12), so strong
     pseudoprimes and Carmichael numbers are judged composite.
  3. Perfect-square split via isqrt (prime squares never reach rho).
  4. Pollard-Brent rho, batch gcd every 128 steps, product reset per
     batch, deterministic start so repeated runs write identical bytes.
Duplicate inputs are factored once and cached.
"""
import os
import sys
from math import gcd, isqrt

# (product of primes, primes) chunks covering every prime below 1000.
_CHUNKS = (
    (614889782588491410, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)),
    (3749562977351496827, (53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
    (4343678784233766587, (101, 103, 107, 109, 113, 127, 131, 137, 139)),
    (538945254996352681, (149, 151, 157, 163, 167, 173, 179, 181)),
    (3534749459194562711, (191, 193, 197, 199, 211, 223, 227, 229)),
    (61247129307885343, (233, 239, 241, 251, 257, 263, 269)),
    (166996819598798201, (271, 277, 281, 283, 293, 307, 311)),
    (473141564456317433, (313, 317, 331, 337, 347, 349, 353)),
    (1101659633899205489, (359, 367, 373, 379, 383, 389, 397)),
    (2370246348458581727, (401, 409, 419, 421, 431, 433, 439)),
    (4340108409515894501, (443, 449, 457, 461, 463, 467, 479)),
    (15916020492768661, (487, 491, 499, 503, 509, 521)),
    (27616086651273059, (523, 541, 547, 557, 563, 569)),
    (41286304414422503, (571, 577, 587, 593, 599, 601)),
    (57479418703449703, (607, 613, 617, 619, 631, 641)),
    (79639838960691551, (643, 647, 653, 659, 661, 673)),
    (114177508858406251, (677, 683, 691, 701, 709, 719)),
    (166344120115920749, (727, 733, 739, 743, 751, 757)),
    (229547234998513507, (761, 769, 773, 787, 797, 809)),
    (315199737746363081, (811, 821, 823, 827, 829, 839)),
    (418706125428900509, (853, 857, 859, 863, 877, 881)),
    (552511361260261967, (883, 887, 907, 911, 919, 929)),
    (747167199075879979, (937, 941, 947, 953, 967, 971)),
    (948892238557, (977, 983, 991, 997)),
)

# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2^64; n is odd and free of factors < 1000
    or a rho split factor, so n >= 2 and no small-base traps remain."""
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES_64
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """One nontrivial factor of composite n via Brent's Pollard rho."""
    y, c, g, r = 2, 1, 1, 1
    while True:
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                for _ in range(128 if r - k >= 128 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g != n:
            return g
        # Batch collapsed to n: replay the last batch step by step.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g != n:
            return g
        y, c, g, r = 2, c + 1, 1, 1


def factor(n):
    """Sorted prime factors of n with multiplicity."""
    out = []
    for i, (prod, primes) in enumerate(_CHUNKS):
        # Once n is below the square of the next unscreened prime, the
        # leftover is prime: skip the remaining gcd chunks entirely.
        if i and n < primes[0] * primes[0]:
            out.append(n)
            out.sort()
            return out
        g = gcd(n, prod)
        if g > 1:
            for p in primes:
                if g % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    if n == 1:
                        return out
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Screened below 1000: a composite leftover is at least 1009^2.
        if m < 1000000 or _is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def solve(data):
    nums = data.split()
    if not nums:
        return b""
    count = int(nums[0])
    cache = {}
    lines = []
    for tok in nums[1:1 + count]:
        x = int(tok)
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = "/input"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
