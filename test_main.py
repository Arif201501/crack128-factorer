"""Independent correctness tests for main.py (oracle: trial division
below 100000, then deterministic Miller-Rabin to the first 12 primes,
then a plain Floyd Pollard rho -- deliberately unlike the solver)."""
import random
import subprocess
import sys
import time
from math import gcd, isqrt

sys.path.insert(0, ".")
from main import factor, solve


def oracle_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def oracle(n):
    out = []
    p = 2
    while p < 100000 and p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1 if p == 2 else 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if oracle_prime(m):
            out.append(m)
            continue
        x = y = 2
        d = 1
        c = 1
        while d == 1:
            x = (x * x + c) % m
            y = (y * y + c) % m
            y = (y * y + c) % m
            d = gcd(abs(x - y), m)
            if d == m:
                c += 1
                x = y = 2
                d = 1
        stack.append(d)
        stack.append(m // d)
    return sorted(out)


def check(n):
    got = factor(n)
    want = oracle(n)
    assert got == want, (n, got, want)
    prod = 1
    for f in got:
        prod *= f
        assert oracle_prime(f), (n, f)
    assert prod == n


def main():
    edge = [2, 3, 4, 5, 6, 360, 561, 1001, 2047, 999999937,
            2**62 - 1, 2**62 - 2, 2**62 - 57, 2**61 - 1, 2**61, 3**39,
            999999937**2, 3215031751, 4294967297, 1000000016000000063,
            3825123056546413051, 341550071728321, 1105, 1729, 41041,
            825265, 321197185, 999983, 1000003, 1009 * 1013, 2 * 2**60]
    for n in edge:
        check(n)
    for n in range(2, 5000):
        check(n)
    rng = random.Random(7)
    cases = []
    for _ in range(300):
        cases.append(rng.randrange(2, 2**62 - 1))
    for _ in range(120):  # semiprimes / prime powers / smooth
        kind = rng.randrange(3)
        if kind == 0:
            cases.append(rng.randrange(2**20, 2**31) | 1)
        elif kind == 1:
            cases.append((rng.randrange(1000, 2**20) | 1) ** 2)
        else:
            n = 1
            for p in (2, 3, 5, 7, 11, 13, 17):
                n *= p ** rng.randint(0, 9)
            cases.append(min(n, 2**62 - 2))
    for n in cases:
        if n >= 2:
            check(n)
    # Sample from the brief, exact bytes.
    assert solve(b"3\n360\n999999937\n1000000016000000063\n") == \
        b"2 2 2 3 3 5\n999999937\n1000000007 1000000009\n"
    # Duplicate handling + single number.
    assert solve(b"1\n2\n") == b"2\n"
    assert solve(b"3\n360\n360\n360\n") == b"2 2 2 3 3 5\n" * 3
    # stdin/stdout fallback end to end.
    r = subprocess.run([sys.executable, "-P", "-s", "main.py"],
                       input=b"3\n360\n999999937\n1000000016000000063\n",
                       capture_output=True, timeout=10)
    assert r.returncode == 0, r.stderr
    assert r.stdout == b"2 2 2 3 3 5\n999999937\n1000000007 1000000009\n"
    # Timing: worst-ish batch, 5 hard semiprimes + 123 mixed.
    hard = [1000000007 * 1000000009, 2147483647 * 2147483629,
            999999937 * 999999929, 1073741827 * 1073741831,
            268435399 * 17179869143]
    batch = hard + [rng.randrange(2, 2**62 - 1) for _ in range(123)]
    data = (str(len(batch)) + "\n" + "\n".join(map(str, batch)) + "\n").encode()
    t0 = time.perf_counter()
    out = solve(data)
    dt = time.perf_counter() - t0
    assert len(out.splitlines()) == 128
    print(f"all tests passed; 128-number hard batch solve: {dt*1000:.1f} ms")


if __name__ == "__main__":
    main()
