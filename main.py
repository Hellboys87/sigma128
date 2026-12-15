import os
from functools import lru_cache
from math import gcd, prod

# Trial-division primes up to 1000.
sieve = bytearray(b"\x01" * 1001)
sieve[:2] = b"\0\0"
for i in range(2, 32):
    if sieve[i]:
        sieve[i * i::i] = bytes(1000 // i - i + 1)
SMALL = [i for i, ok in enumerate(sieve) if ok]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # Miller-Rabin, n < 2**64


def is_prime(n):
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
            continue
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


def pollard_brent(n):
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1 and r <= 1 << 20:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g, k = gcd(q, n), k + 128
            r <<= 1
        if g == n:  # both factors in one batch: replay it slowly
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1  # unlucky polynomial: restart with the next constant


@lru_cache(None)
def sigma(x):
    n, factors = x, {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        n = stack.pop()
        if is_prime(n):
            factors[n] = factors.get(n, 0) + 1
        else:
            d = pollard_brent(n)
            stack += d, n // d
    return prod((p ** (e + 1) - 1) // (p - 1) for p, e in factors.items())


def main():
    src = os.getenv("MAKEFUN_INPUT_DIR", "/input")
    dst = os.getenv("MAKEFUN_OUTPUT_DIR", "/output")
    name = sorted(os.listdir(src))[0]
    with open(os.path.join(src, name)) as f:
        count, *xs = map(int, f.read().split())
    out = os.path.splitext(name)[0] + ".out"
    with open(os.path.join(dst, out), "w") as f:
        f.write("\n".join(map(str, map(sigma, xs[:count]))) + "\n")


if __name__ == "__main__":
    main()
