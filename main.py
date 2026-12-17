# SPDX-License-Identifier: MIT
"""Factor up to 128 integers below 2^62, fast.

Strategy: strip small prime factors (a gcd against a primorial in C
decides whether any trial division is needed at all), decide primality
with a deterministic Miller-Rabin test (the seven bases proven for all
numbers below 2^64, with smaller proven base sets for smaller inputs),
split remaining composites with Pollard's rho using Brent's cycle
search and batched gcds, and shortcut perfect squares/cubes.
"""
import os
from math import gcd, isqrt, prod

# Odd primes up to 97, and their product.
_SMALL = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)
_PRIMORIAL_SMALL = 1152783981972759212376551073665878035

# Primes from 101 to 997.  Their product is built once at import with
# math.prod; a single gcd against it tells whether trial division by
# any of them can succeed, which is far cheaper than dividing by each
# one in Python or letting rho hunt a three-digit factor.
_MEDIUM = (
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163,
    167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
    239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311,
    313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389,
    397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641,
    643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727,
    733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821,
    823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_PRIMORIAL_MEDIUM = prod(_MEDIUM)

# Deterministic Miller-Rabin base sets by size.  The last set is the
# well-known seven bases that decide every integer below 2^64.
_BASES_TINY = (2,)
_BASES_2 = (2, 3)
_BASES_3 = (2, 3, 5)
_BASES_4 = (2, 3, 5, 7)
_BASES_5 = (2, 3, 5, 7, 11)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64 (n odd, not divisible by
    any prime <= 97, unless n itself is such a prime)."""
    if n < 2047:
        bases = _BASES_TINY
    elif n < 1373653:
        bases = _BASES_2
    elif n < 25326001:
        bases = _BASES_3
    elif n < 3215031751:
        bases = _BASES_4
    elif n < 2152302898747:
        bases = _BASES_5
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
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


def rho(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    The polynomial constant is derived from the high bits of n so
    different inputs walk different sequences; the inner loops are
    unrolled eight steps at a time, which measurably beats a plain
    range loop in CPython, and gcds are batched every 64 steps.
    """
    c = ((n >> 17) % 97) + 1
    y = 2
    m = 64
    while True:
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            x = y
            s = r
            while s >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                s -= 8
            while s:
                y = (y * y + c) % n
                s -= 1
            k = 0
            while k < r:
                ys = y
                s = m if r - k > m else r - k
                while s >= 8:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    s -= 8
                while s:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    s -= 1
                g = gcd(q, n)
                if g != 1:
                    break
                k += m
            r <<= 1
        if g == n:
            # The batched product hit both factors at once (or the
            # sequence collided modulo n itself); replay the last
            # batch one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate polynomial for this n: retry with another one.
        c += 2
        y = 2 + c


def factor(n):
    """Sorted list of prime factors of n, with multiplicity."""
    out = []
    # Strip factors of two via the trailing-zero count.
    tz = (n & -n).bit_length() - 1
    if tz:
        out.extend([2] * tz)
        n >>= tz
    # One gcd against each primorial (C code) decides whether any
    # trial division in that range can succeed; only then divide.
    if gcd(n, _PRIMORIAL_SMALL) > 1:
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
    if n > 1 and gcd(n, _PRIMORIAL_MEDIUM) > 1:
        for p in _MEDIUM:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
    if n == 1:
        return out
    # Invariant: every prime factor of what remains exceeds 997, so
    # anything below 1009^2 left on the stack is prime outright.
    stack = [n]
    push = stack.append
    pop = stack.pop
    while stack:
        x = pop()
        if x == 1:
            continue
        if x < 1018081 or is_prime(x):
            out.append(x)
            continue
        s = isqrt(x)
        if s * s == x:
            push(s)
            push(s)
            continue
        # Perfect-cube shortcut (prime cubes are otherwise rho work
        # proportional to the square root of the cube root).  Below
        # 10^9 rho is already cheap, and the float cube root of a
        # number under 2^62 is within one of the true root.
        if x > 1000000000:
            r = round(x ** (1.0 / 3.0))
            cubed = False
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand * cand * cand == x:
                    push(cand)
                    push(cand)
                    push(cand)
                    cubed = True
                    break
            if cubed:
                continue
        d = rho(x)
        push(d)
        push(x // d)
    out.sort()
    return out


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
    lines = []
    for token in data[1:1 + count]:
        value = int(token)
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, factor(value)))
            cache[value] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())


if __name__ == "__main__":
    main()
