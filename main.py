import os
from math import gcd, isqrt

# Small primes for cheap trial division (sieve to 1000).
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if bs[i]]

SMALL = _sieve(1000)

# Deterministic Miller-Rabin bases for n < 2^64.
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

def pollard(n):
    """Brent's variant of Pollard rho; returns a nontrivial factor of n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    seed = 1
    while True:
        y = seed + 1
        c = seed * 7 + 1
        m = 128
        g = 1
        r = 1
        q = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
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
        seed += 1

def factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    # Perfect squares / cubes factor faster through their root.
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    d = pollard(n)
    factor_into(d, out)
    factor_into(n // d, out)

_CACHE = {}

def sigma(x):
    hit = _CACHE.get(x)
    if hit is not None:
        return hit
    ans = _sigma(x)
    _CACHE[x] = ans
    return ans

def _sigma(x):
    n = x
    result = 1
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
    if n == 1:
        return result
    if is_prime(n):
        return result * (n + 1)
    facs = []
    factor_into(n, facs)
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

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    names.sort()
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read().split()
        nums = [int(t) for t in data]
        if not nums:
            answers = []
        else:
            count = nums[0]
            answers = [str(sigma(x)) for x in nums[1:1 + count]]
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w") as fh:
            fh.write("\n".join(answers))
            if answers:
                fh.write("\n")
        os.chmod(out_path, 0o644)

if __name__ == "__main__":
    main()
