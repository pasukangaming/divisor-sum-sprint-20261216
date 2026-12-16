"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for CPU time in CPython:
  * Small prime factors are detected for all numbers at once per number
    with a single gcd against the primorial of the primes below 1000;
    trial division only runs for numbers that actually have such a factor.
  * Primality is decided by deterministic Miller-Rabin: the smallest
    known base set for the size of the number, and Jim Sinclair's
    seven bases (valid below 2^64) for large numbers.  This rejects the
    strong pseudoprimes and Carmichael numbers that fool small base sets.
  * Perfect squares split instantly through isqrt, and a few Fermat
    steps catch products of two very close primes.
  * Remaining composite cores are factored with Pollard's rho in
    Brent's form, but several cores are iterated *packed together*:
    the sequence runs modulo the product of the cores, so one Python
    loop step advances every core's rho sequence at once (the packed
    sequence reduced modulo a core is exactly that core's sequence).
    Batch gcds against the packed modulus reveal which cores split.
    A core whose polynomial closes without a factor is retried alone
    with a different constant.
  * Duplicate inputs and repeated sub-cores are cached.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL_PRIMES = _primes_below(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# Deterministic Miller-Rabin base sets by size (smallest strong
# pseudoprime bounds for the first prime bases; Sinclair's set last).
_SINCLAIR = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^62 (n odd, no factor < 1000
    unless n itself is a small prime left over from trial division)."""
    if n < 2152302898747:
        if n < 3215031751:
            if n < 25326001:
                if n < 1373653:
                    bases = (2,) if n < 2047 else (2, 3)
                else:
                    bases = (2, 3, 5)
            else:
                bases = (2, 3, 5, 7)
        elif n < 4759123141:
            bases = (2, 7, 61)
        else:
            bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _SINCLAIR
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def _backtrack(n, x, ys, c, steps):
    """Re-walk one batch step by step to isolate a proper factor."""
    y = ys
    for _ in range(steps):
        y = (y * y + c) % n
        g = gcd(x - y, n)
        if g > 1:
            return g if g < n else None
    return None


def _rho_single(n):
    """Pollard-Brent for one composite n; retries with new constants
    whenever a polynomial closes without revealing a factor."""
    c = 6
    while True:
        y = 2
        r = 16
        found = None
        while found is None and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                k += lim
                g = gcd(q, n)
                if g > 1:
                    found = g if g < n else _backtrack(n, x, ys, c, lim)
                    break
            r += r >> 1
        if found is not None:
            return found
        c += 1


def _rho_packed(cores):
    """Split every composite in `cores` (distinct, odd, no small
    factor).  Returns {core: proper factor}; cores whose polynomial
    failed are absent and must be retried individually."""
    results = {}
    # Spread the largest cores over the packs so no pack carries all
    # of the potentially hard numbers.
    ordered = sorted(cores, reverse=True)
    packs_count = (len(ordered) + 3) // 4
    packs = [ordered[i::packs_count] for i in range(packs_count)]
    c = 5
    for pack in packs:
        active = list(pack)
        modulus = prod(active)
        y = 2
        r = 16
        while active and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % modulus
            k = 0
            while k < r and active:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                k += lim
                if gcd(q, modulus) > 1:
                    resolved = []
                    for m in active:
                        gm = gcd(q, m)
                        if gm > 1:
                            if gm < m:
                                results[m] = gm
                            else:
                                d = _backtrack(m, x % m, ys % m, c, lim)
                                if d is not None:
                                    results[m] = d
                            resolved.append(m)
                    if resolved:
                        done = set(resolved)
                        active = [m for m in active if m not in done]
                        if active:
                            modulus = prod(active)
                            x %= modulus
                            y %= modulus
            r += r >> 1
    return results


def _fermat_close(n):
    """A few Fermat steps: catches a product of two close primes,
    which rho would otherwise spend ~sqrt(p) steps on."""
    a = isqrt(n) + 1
    for _ in range(4):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def sigma_all(values):
    """sigma(x) for each distinct x in `values`, as a dict."""
    sigma = {}
    jobs = []  # (value, remaining core) needing core factorisation
    for value in values:
        total = 1
        m = value
        if gcd(m, _PRIMORIAL) > 1:
            for p in _SMALL_PRIMES:
                if p * p > m:
                    break
                if m % p == 0:
                    power = p
                    m //= p
                    while m % p == 0:
                        m //= p
                        power *= p
                    total *= (power * p - 1) // (p - 1)
                    if m == 1 or gcd(m, _PRIMORIAL) == 1:
                        break
        sigma[value] = total
        if m > 1:
            jobs.append((value, m))

    prime_cache = {}
    split_cache = {}
    # Work items: (value, core, multiplicity).  The core's prime
    # exponents are multiplied by `multiplicity` (from square roots).
    items = [(value, m, 1) for value, m in jobs]
    while items:
        cores = []
        next_items = []
        for value, m, mult in items:
            prime = prime_cache.get(m)
            if prime is None:
                prime = is_prime(m)
                prime_cache[m] = prime
            if prime:
                sigma[value] *= (pow(m, mult + 1) - 1) // (m - 1)
                continue
            root = isqrt(m)
            if root * root == m:
                next_items.append((value, root, mult * 2))
                continue
            d = split_cache.get(m)
            if d is None:
                d = _fermat_close(m)
                if d is not None and 1 < d < m:
                    split_cache[m] = d
                else:
                    cores.append((value, m, mult))
                    continue
            next_items.append((value, d, mult))
            next_items.append((value, m // d, mult))
        if cores:
            distinct = list({m for _, m, _ in cores})
            splits = _rho_packed(distinct)
            for m in distinct:
                d = splits.get(m)
                if d is None or not 1 < d < m or m % d:
                    d = _rho_single(m)
                split_cache[m] = d
            for value, m, mult in cores:
                d = split_cache[m]
                next_items.append((value, d, mult))
                next_items.append((value, m // d, mult))
        items = next_items
    return sigma


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isdir(in_dir):
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
        names.sort()
        with open(os.path.join(in_dir, names[0]), "rb") as handle:
            data = handle.read()
        out_path = os.path.join(out_dir, names[0][:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    numbers = list(map(int, data.split()))
    values = numbers[1 : 1 + numbers[0]] if numbers else []
    sigma = sigma_all(list(dict.fromkeys(values)))
    text = "\n".join(str(sigma[value]) for value in values)
    if text:
        text += "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as handle:
            handle.write(text)


if __name__ == "__main__":
    main()
