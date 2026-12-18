#!/usr/bin/env python3
"""Exact checks for Linear Diophantine quadruples for an arithmetic progression.

No packages are needed. Run without -O. The checks illustrate the results;
they do not replace the universal arguments in the paper.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm


def divisors(n):
    """Yield the positive divisors of n > 0, in pairs."""
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            yield d
            if n != d * d:
                yield n // d


def splits(m, b):
    """Theorem 7: all (g, f, k, s, t, content) at step 2m, m > 0."""
    if m <= 0:
        raise ValueError('expected a positive half-step')
    for g in divisors(gcd(m, b)):
        h = b // g
        if (g - h) % 2:
            continue
        for f in (1, 3):
            if gcd(f, g) != 1:
                continue
            for k in (1, 2):
                if m % (g * k**2):
                    continue
                r = m // (g * k**2)
                x0, y0 = f*f*h - g, h - (4-f)**2 * g
                for s in divisors(r):
                    if x0 % (k**3 * s):
                        continue
                    for t in divisors(r // s):
                        if y0 % (k**3 * t) or (s*t - k) % 2:
                            continue
                        if gcd(s, f*t) == 1 and s != f*t and f*t != 3*s:
                            yield g, f, k, s, t, r // (s*t)


def check_edges(a, b, members, roots=None):
    """Each tuple (u,v) denotes uX+v. Compare all three coefficients."""
    assert len(members) == len(set(members)) == 4
    assert all(u != 0 for u, _ in members)
    for i, ((u, v), (w, z)) in enumerate(combinations(members, 2)):
        if roots is None:
            j = isqrt(u*w)
            ell = (u*z + v*w + a) // (2*j)
        else:
            j, ell = roots[i]
        assert (u*w, u*z + v*w + a, v*z + b) == (j*j, 2*j*ell, ell*ell)


def check_examples():
    check_edges(14, 11, [(4, 2), (9, 7), (25, 19), (49, 35)])
    check_edges(28, 11, [(50, 19), (8, 2), (98, 35), (18, 7)],
                [(-20, -7), (70, 26), (30, 12), (28, 9), (-12, -5), (42, 16)])
    check_edges(6, 1, [(4, -2), (1, -4), (9, -12), (1, 0)])
    check_edges(16, 9, [(16, 8), (1, 0), (25, 14), (36, 20)])
    # Entries are (step, offset, ordinary class count, canonical class count).
    for a, b, c, cc in [(6, 9, 0, 0), (6, 1, 2, 2), (28, 11, 1, 0),
                        (54, 27, 4, 2), (18, 25, 2, 0)]:
        data = sorted(splits(a // 2, b))
        assert (len(data), sum(row[-1] == 1 for row in data)) == (c, cc)
        print(f'(a, b) = ({a}, {b}): {data}')
    assert sorted(splits(9, 25)) == [(1, 1, 1, 3, 1, 3), (1, 3, 1, 1, 3, 3)]


def check_windows():
    for m, first in [(1120, 9), (3360, 11)]:
        for z in range(1, first + 1):
            ok = any(row[-1] == 1 for row in splits(m, z*z))
            assert ok == (z < first)
    freq = [0]
    for j in range(1, 841):
        success = any(j % q == 0 for q in (3, 5, 7, 8))
        freq.append(freq[-1] + (2 if success else -3))
    assert freq[-1] == 0
    assert [(i, d) for i, d in enumerate(freq) if d >= 9 or d <= -11] == [(372, 9), (467, -11)]


def check_moment():
    x = 10**6
    # The four exceptions all contribute, since x >= 3360.
    total = x + (x - 1)//2 + x//8 + x//16 + 4
    running_lcm, maximum = 1, 0
    mean = Fraction(27, 16)
    for t in range(1, 257):
        running_lcm = lcm(running_lcm, t)
        if t < 3:
            continue
        modulus = 8 * running_lcm // 3
        mean += Fraction(1, modulus)
        total += x // modulus
        if modulus <= x:
            maximum = t + 1
    assert modulus > x and (maximum, total) == (16, 1795416)
    error = Fraction(3*259, 8*2**256)
    assert int(mean * 10**20) == int((mean + error) * 10**20) == 179541767106467495477
    print(f'R({x}) = {maximum}, S({x}) = {total}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O or -OO to enable all checks.')
    check_examples()
    check_windows()
    check_moment()
    print('All checks passed.')
