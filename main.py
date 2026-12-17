import glob
import math
import os
import random
import sys

# Sigma from prime factorisation: small-prime trial division,
# deterministic Miller-Rabin below 2^64, Brent Pollard rho.
def _sieve(limit=10000):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * len(bs[i * i::i])
    return [i for i, v in enumerate(bs) if v]


SMALL = _sieve()
BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
rng = random.Random(1234567)


def is_prime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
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


def rho(n):
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(n)
        c = rng.randrange(1, n)
        m = 512
        g = 1
        r = 1
        q = 1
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
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def pminus1(n, bound=200000):
    # Pollard p-1 stage 1 with C-speed modular pow: catches
    # factors whose p-1 is bound-smooth before rho runs.
    a = 2
    for p in SMALL:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        a = pow(a, q, n)
    g = math.gcd(a - 1, n)
    return g if 1 < g < n else None


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pminus1(n) or rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    # Multiplicative: product over prime powers of the
    # geometric series 1 + p + ... + p^e.
    if x == 1:
        return 1
    result = 1
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            term = 1
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                term += power
            result *= term
    if n == 1:
        return result
    facs = []
    factor(n, facs)
    facs.sort()
    i = 0
    while i < len(facs):
        p = facs[i]
        term = 1
        power = 1
        while i < len(facs) and facs[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def solve_bytes(raw):
    data = list(map(int, raw.split()))
    if not data:
        return ""
    n = data[0]
    cache = {}
    out = []
    for x in data[1:1 + n]:
        if x not in cache:
            cache[x] = sigma(x)
        out.append(str(cache[x]))
    return "\n".join(out) + "\n"


def main():
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            name = os.path.basename(path)[:-3]
            with open(path, "rb") as fh:
                result = solve_bytes(fh.read())
            with open(f"/output/{name}.out", "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
