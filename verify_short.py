"""Check the finite-difference manuscript against the preceding exact verifier."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from verify_base3 import (E, O, beta, check, coefficient, crt_value, fermat, mod,
                          primerange, rank_mod, split)


@lru_cache(None)
def terms(j, t):
    u, r = split(j)
    return [(1 / (t + i + F(r, 3)), 1 / (t + 1 - i - F(r, 3)))
            for i in range(1, u + 1)]


@lru_cache(None)
def primitive(j, t, diagonal):
    if diagonal:
        return sum((a*a + b*b for a, b in terms(j, t)), F())
    return sum((a-b for a, b in terms(j, t)), F())


@lru_cache(None)
def harmonic(v):
    return sum((O(1, n) - O(0, n) for n in range(1, v+1)), F())


def entry(a, b, v, gamma):
    z = F(-1, 6)
    if a == b:
        return primitive(a, z, True) - primitive(a, F(v), True)
    delta = primitive(a, z, False) - primitive(a, F(v), False)
    delta -= primitive(b, z, False) - primitive(b, F(v), False)
    return coefficient(a, b) * (delta + ((a % 3 != 0) - (b % 3 != 0)) * (gamma - harmonic(v)))


def factor(j, opposite, L):
    u, r = split(j)
    denoms = [x.denominator for pair in terms(j, F(-1, 6)) for x in pair]
    for sign in (-1, 1):
        denoms.extend(F(3, 3*i + sign*r).denominator for i in range(1, L+sign*u+1))
    for k in opposite:
        denoms.extend([abs(j-k), j+k])
    scale = 1
    for n in filter(None, denoms):
        scale = scale // gcd(scale, n) * n
    return scale


def verify(max_m):
    entries = ranks = squares = pole_cases = 0
    offsets = set()
    for m in range(4, max_m+1):
        A = [j for j in range(1, 3*m+1) if j % 3 != 2]
        B = [j for j in range(1, 3*m+1) if j % 3 != 1]
        primes = primerange(6*m+1, 24*m+6)
        c = crt_value(primes, denominator=1)
        for L in range(2*m-3, 2*m+1):
            d = [factor(a, B, L) for a in A]
            e = [factor(b, A, L) for b in B]
            for side, poles, scales, fractional_opposite in (
                    ('A', A, d, 2), ('B', B, e, 1)):
                for j, scale in zip(poles, scales):
                    for p in primerange(3*m+1, 9*m+1):
                        if scale % p:
                            continue
                        if j % 3 == 0:
                            cap = 3*m+j if fractional_opposite == p%3 else 2*j
                        elif j%3 == p%3:
                            cap = 6*m+j
                        else:
                            cap = max(6*m-j, (6*m+j)//2)
                        check(p <= cap and scale % (p*p) != 0,
                              'large-prime bound', m, L, side, j, p)
            for target in (F(0), F(1, 2), F(-7, 15), c):
                gamma = 3 + F(9, 2)*target
                g = gamma.denominator
                matrix = []
                for a, da in zip(A, d):
                    row = []
                    for b, eb in zip(B, e):
                        value = entry(a, b, L, gamma)
                        check(value == beta(a, b, L, gamma), 'old/new', m, L, a, b)
                        scaled = g*g*da*eb*value
                        check(scaled.denominator == 1, 'lcm', m, L, a, b)
                        row.append(scaled.numerator)
                        entries += 1
                    matrix.append(row)
                if target != c:
                    continue
                for p in primes:
                    h = p//6
                    check(fermat(p) == mod(c, p), 'test target')
                    nodes = range(min(L, h)+1, max(L, h)+1)
                    sign = 1 if h >= L else -1
                    U = [[mod(g*da*E(a,n),p) for n in nodes] for a,da in zip(A,d)]
                    V = [[mod(g*eb*O(b,n),p) for n in nodes] for b,eb in zip(B,e)]
                    if any((3*n+j) % p == 0 for n in nodes for j in set(A+B)):
                        pole_cases += 1
                    reduced = [[v % p for v in row] for row in matrix]
                    for i, row in enumerate(U):
                        for j, col in enumerate(V):
                            check(reduced[i][j] == sign*sum(x*y for x,y in zip(row,col)) % p,
                                  'factorization', m, L, p, i, j)
                    rank = rank_mod(reduced,p)
                    check(rank <= abs(h-L), 'rank', m, L, p)
                    ranks += 1
                    if h-L == 2*m and (h+3)//4 == m:
                        check(rank == 2*m, 'square', m, L, p)
                        offsets.add(2*m-L)
                        squares += 1
    check(offsets == {0,1,2,3}, 'endpoint offsets', offsets)
    print(f'm = 4..{max_m}, all four endpoints per m')
    print(f'Exact entry comparisons and lcm checks: {entries}')
    print(f'Modular product and rank checks: {ranks}, including {pole_cases} nodal-pole cases')
    print(f'Invertible square products: {squares}, endpoint offsets: {sorted(offsets)}')


if __name__ == '__main__':
    verify(20)
