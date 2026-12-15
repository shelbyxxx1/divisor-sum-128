"""Sigma(X) for X < 2^62: trial division by primes below 1000,
deterministic Miller-Rabin (7 bases, exact below 2^64), Pollard-Brent
with batched gcd and varying constants, perfect-power handling.
Duplicate inputs are cached; results are exact Python integers."""
import os
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
PRIMES = [i for i, v in enumerate(_sieve) if v]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_cache = {}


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
        if a % n == 0:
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


def rho(n):
    """One nontrivial factor of composite n (Brent, gcd every 128 steps)."""
    attempt = 0
    while True:
        y = 2 + attempt
        c = 1 + attempt
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1 and r <= (1 << 22):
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
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
        attempt += 1


def perfect_power(n):
    r = isqrt(n)
    if r * r == n:
        return r, 2
    for e in (3, 5):
        r = int(round(n ** (1.0 / e)))
        for cand in range(max(2, r - 2), r + 3):
            if cand ** e == n:
                return cand, e
    return None


def factor(n):
    """Prime factorization of n as {prime: exponent}."""
    if n == 1:
        return {}
    if is_prime(n):
        return {n: 1}
    pp = perfect_power(n)
    if pp:
        root, e = pp
        return {p: k * e for p, k in factor(root).items()}
    d = rho(n)
    out = factor(d)
    for p, k in factor(n // d).items():
        out[p] = out.get(p, 0) + k
    return out


def sigma(x):
    if x in _cache:
        return _cache[x]
    n = x
    result = 1
    for p in PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            result *= (p ** (e + 1) - 1) // (p - 1)
            if n == 1:
                break
    if n > 1:
        for p, e in factor(n).items():
            result *= (p ** (e + 1) - 1) // (p - 1)
    _cache[x] = result
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name)) as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1:1 + nums[0]]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(str(sigma(x)) for x in xs) + "\n")


if __name__ == "__main__":
    main()
