"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for the mix these tests hold (large primes, a few hard
semiprimes, smooth numbers, prime powers and squares, and numbers that
fool weak primality tests):

* strip the prime factors up to 100 by direct trial division (the power
  of two comes out with one bit trick), which finishes smooth inputs
  and shrinks everything else;
* decide primality of what is left with a Miller-Rabin test that is
  deterministic for every integer below 2^64 (the seven bases
  2, 325, 9375, 28178, 450775, 9780504, 1795265022), using the cheaper
  proven set 2, 7, 61 below 4,759,123,141 -- so strong pseudoprimes and
  Carmichael numbers are still judged composite;
* take perfect squares (and cubes) apart by root extraction instead of
  searching for their factors, so a squared prime near 2^31 is instant;
* probe a short run of Fermat difference-of-squares steps first, which
  splits a product of two close large primes at once, then split the
  remaining composites with Pollard's rho in Brent's form, batching
  128 steps between gcds, and retry with a fresh polynomial constant
  whenever a cycle closes without revealing a factor (the x^2 + 1
  from 2 failure mode);
* cache sigma per distinct input value, since inputs may repeat.

sigma is then the product over prime powers p^e of (p^(e+1) - 1)/(p - 1),
computed in exact integer arithmetic however large it grows.
"""

import os
from math import gcd, isqrt

# Odd primes up to 100; 2 is handled separately by trailing-zero count.
_SMALL = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Deterministic for n < 4,759,123,141.
_BASES_32 = (2, 7, 61)


def _is_prime(n):
    """Deterministic primality for n < 2^64.

    Callers only pass values with no prime factor <= 100, so n > 100
    and no base below is a multiple of n.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES_32 if n < 4759123141 else _BASES_64:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    # Deterministic retry ladder: a fresh constant (and start) whenever
    # one polynomial's cycle closes mod n without splitting it.
    for c in (1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
    # Unreachable in practice; the ladder above always splits first.
    raise ArithmeticError("pollard failed")


def _factor_into(n, mult, counts):
    """Add the prime factorisation of n, exponents scaled by mult."""
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        _factor_into(root, mult * 2, counts)
        return
    if _is_prime(n):
        counts[n] = counts.get(n, 0) + mult
        return
    # A perfect cube (prime cubes are common here) splits by root too.
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            _factor_into(cand, mult * 3, counts)
            return
    if n.bit_length() > 40:
        # Fermat probe: a^2 - n a perfect square splits n as
        # (a - b)(a + b). 128 steps cost microseconds and catch any
        # pair of factors close enough to masquerade as a square,
        # which Pollard would otherwise spend milliseconds on.
        a = isqrt(n)
        b2 = a * a - n
        for _ in range(128):
            b2 += 2 * a + 1
            a += 1
            b = isqrt(b2)
            if b * b == b2:
                _factor_into(a - b, mult, counts)
                _factor_into(a + b, mult, counts)
                return
    d = _pollard(n)
    _factor_into(d, mult, counts)
    _factor_into(n // d, mult, counts)


def _sigma(x):
    counts = {}
    n = x
    # Power of two in one step.
    e = (n & -n).bit_length() - 1
    if e:
        counts[2] = e
        n >>= e
        if n == 1:
            return (1 << (e + 1)) - 1
    for p in _SMALL:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            counts[p] = e
            if n == 1:
                break
    if n > 1:
        # A leftover below 101^2 with no small factor is prime; the
        # general path would reach the same answer through _is_prime,
        # but this skips it for the many small smooth remainders.
        if n < 10201:
            counts[n] = counts.get(n, 0) + 1
        else:
            _factor_into(n, 1, counts)
    total = 1
    for p, e in counts.items():
        # 1 + p + ... + p^e, built up to keep the numbers small.
        term = 1
        power = 1
        for _ in range(e):
            power *= p
            term += power
        total *= term
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    out = []
    append = out.append
    for token in data[1:1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = _sigma(x)
            cache[x] = ans
        append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out))
        fh.write("\n")


if __name__ == "__main__":
    main()
