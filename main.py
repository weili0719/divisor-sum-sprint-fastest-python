"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Strategy, fastest first:
  1. Strip prime factors up to 1000 with one gcd against their primorial
     (a single C-level gcd replaces 168 trial divisions).
  2. Perfect squares fall to isqrt, so p^2 with p near 2^31 never reaches
     Pollard rho.
  3. Deterministic Miller-Rabin for 64-bit integers (the seven-base set
     of Jim Sinclair) removes primes.
  4. Remaining composites are split by Pollard's rho with Brent cycle
     search, run in batch: several numbers share one walk modulo their
     product (CRT packing), so one Python loop advances every walk at
     once while the big-integer arithmetic stays in C.  A batch gcd
     against the product reveals a factor of whichever component
     collided first; solved numbers drop out of the modulus and the
     walk continues without restarting.

Input : /input/<id>.in  -- N, then N lines each holding one X.
Output: /output/<id>.out -- one sigma(X) per line.
Falls back to stdin/stdout when /input holds no case file.
"""

import os
import sys
from math import gcd, isqrt

# Deterministic strong Miller-Rabin bases for every n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_SMALL_LIMIT = 1000
# Tuned on mixed 128-case inputs: groups of about eight keep the packed
# modulus near 500 bits, where C big-integer steps stay cheap, while
# still advancing several rho walks per Python loop iteration.
_BATCH_SIZE = 8


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL_PRIMES = _primes_upto(_SMALL_LIMIT)
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p

# Chunked primorials let extraction find which small primes divide a
# number with a handful of gcds instead of trial-dividing by all of them.
_CHUNKS = []
for _i in range(0, len(_SMALL_PRIMES), 16):
    _chunk = _SMALL_PRIMES[_i:_i + 16]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _CHUNKS.append((_prod, _chunk))


def _is_prime(n):
    """Deterministic Miller-Rabin, exact for n < 2^64."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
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


def _batch_split(nums):
    """Return a proper divisor for every composite in nums.

    One Brent walk modulo N = prod(nums) advances the Pollard rho walk
    of every component simultaneously.  When a batch gcd against N
    exceeds 1, the batch is replayed step by step to isolate which
    components collided; those leave the modulus (the walk state is
    reduced modulo the smaller N) and the walk carries on.
    """
    # Identical components would collide as a whole and never split;
    # split each distinct value once and share the divisor.
    uniq = list(dict.fromkeys(nums))
    if len(uniq) < len(nums):
        by_value = dict(zip(uniq, _batch_split(uniq)))
        return [by_value[n] for n in nums]
    result = [0] * len(nums)
    remaining = list(range(len(nums)))
    modulus = 1
    for n in nums:
        modulus *= n
    c = 1
    y = 2
    r = 1
    while remaining:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        restart = False
        while k < r and remaining:
            ys = y
            q = 1
            step = 128 if r - k > 128 else r - k
            for _ in range(step):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += step
            if gcd(q, modulus) == 1:
                continue
            # Replay the batch to isolate the colliding components.
            yy = ys
            found = []
            for _ in range(step):
                yy = (yy * yy + c) % modulus
                g = gcd(x - yy, modulus)
                if g > 1:
                    for idx in list(remaining):
                        d = gcd(g, nums[idx])
                        if 1 < d < nums[idx]:
                            result[idx] = d
                            found.append(idx)
                            remaining.remove(idx)
                    if not remaining:
                        break
            if not remaining:
                break
            if found:
                modulus = 1
                for idx in remaining:
                    modulus *= nums[idx]
                x %= modulus
                y %= modulus
            else:
                # Every hit was a whole component; try a new polynomial.
                restart = True
                break
        if not remaining:
            break
        if restart or r > (1 << 24):
            c += 1
            y = 2 + c
            r = 1
        else:
            r *= 2
    return result


def _sigma_all(xs):
    """sigma(x) for every x in xs, via prime factorisation."""
    uniq = list(dict.fromkeys(xs))
    if len(uniq) < len(xs):
        by_value = dict(zip(uniq, _sigma_all(uniq)))
        return [by_value[x] for x in xs]
    factors = [dict() for _ in xs]
    tasks = []  # (value, exponent multiplier, index into xs)
    for i, x in enumerate(xs):
        n = x
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for chunk_prod, chunk in _CHUNKS:
                if gcd(g, chunk_prod) > 1:
                    for p in chunk:
                        if n % p == 0:
                            e = 0
                            while n % p == 0:
                                n //= p
                                e += 1
                            factors[i][p] = e
        if n > 1:
            tasks.append((n, 1, i))
    while tasks:
        deferred = []
        composites = []
        for n, mult, i in tasks:
            root = isqrt(n)
            if root * root == n:
                deferred.append((root, mult * 2, i))
            elif _is_prime(n):
                factors[i][n] = factors[i].get(n, 0) + mult
            else:
                composites.append((n, mult, i))
        if composites:
            # Largest first: the hard semiprimes share the early batches.
            composites.sort(key=lambda t: t[0], reverse=True)
            for start in range(0, len(composites), _BATCH_SIZE):
                group = composites[start:start + _BATCH_SIZE]
                divisors = _batch_split([t[0] for t in group])
                for (n, mult, i), d in zip(group, divisors):
                    deferred.append((d, mult, i))
                    deferred.append((n // d, mult, i))
        tasks = deferred
    out = []
    for fac in factors:
        sigma = 1
        for p, e in fac.items():
            sigma *= (pow(p, e + 1) - 1) // (p - 1)
        out.append(sigma)
    return out


def main():
    in_path = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = "/input/" + name
            out_path = "/output/" + name[:-3] + ".out"
            break
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1:1 + nums[0]]
    text = "\n".join(map(str, _sigma_all(xs))) + "\n"
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
