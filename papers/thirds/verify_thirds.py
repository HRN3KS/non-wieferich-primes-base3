"""Exact finite checks accompanying the paper on poles at thirds (Python 3.8+).

Run python -B -O papers/thirds/verify_thirds.py from the repository root,
or use the script's absolute path from another directory. No third-party packages.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, gcd, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from verify_base3 import E, O, T0, beta, check, coefficient, fermat, mod, primerange, rank_mod
from verify_short import entry, factor
from research.base5.verify_base5_common_matrix import determinant as rational_det, evaluate, interpolate


def indices(m):
    return ([j for j in range(1, 3*m+1) if j % 3 != 2],
            [j for j in range(1, 3*m+1) if j % 3 != 1])


def check_collisions():
    total = even = 0
    for m in range(1, 41):
        for v in range(2, 91):
            if v % 3 == 0:
                continue
            # Fold by sign, also at the singleton orbits 0 and v/2.
            a, b = [Counter(min(j % v, (-j) % v) for j in side)
                    for side in indices(m)]
            capacity = sum((a & b).values())
            r, s = m % v, pow(3, -1, v)
            check(capacity == 2*m-min(r, v-r, s, v-s), "collision capacity", m, v)
            total += 1
            even += (v % 2 == 0)
    check(0 < even < total, "missing parity")
    print(f"Collision capacities: {total} (including {even} even moduli).")


def valuation(x, p):
    """p-adic valuation of a nonzero Fraction."""
    def multiplicity(n):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        return k
    check(x != 0, "zero valuation input")
    return multiplicity(x.numerator) - multiplicity(x.denominator)


def smith_exponents(matrix, p):
    """Eliminate over Q with a pivot of smallest p-adic valuation.

    All elimination multipliers are p-integral. The discarded pivot therefore
    contributes one local Smith exponent, even if its own valuation is negative.
    """
    a = [row[:] for row in matrix]
    exponents = []
    while a:
        n = len(a)
        pivots = ((valuation(x, p), i, j) for i, row in enumerate(a)
                  for j, x in enumerate(row) if x)
        pivot = min(pivots, default=None)
        check(pivot is not None, "singular test matrix", p)
        order, i, j = pivot
        exponents.append(order)
        a[0], a[i] = a[i], a[0]
        for row in a:
            row[0], row[j] = row[j], row[0]
        a = [[row[k] - row[0]*a[0][k]/a[0][0] for k in range(1, n)] for row in a[1:]]
    check(exponents == sorted(exponents), "Smith order", p)
    return exponents


def exact_det(matrix):
    """Leibniz formula for the small rational certificates."""
    value = F(0)
    for perm in permutations(range(len(matrix))):
        inversions = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
        value += (-1)**inversions*prod(row[j] for row, j in zip(matrix, perm))
    return value


def check_minor_sums(matrix, p, exponents):
    """Independent 4-by-4 certificate via every square minor and Leibniz's formula."""
    for k in range(1, len(matrix)+1):
        values = []
        for rows in combinations(range(len(matrix)), k):
            for cols in combinations(range(len(matrix)), k):
                det = exact_det([[matrix[i][j] for j in cols] for i in rows])
                if det:
                    values.append(valuation(det, p))
        check(values and min(values) == sum(exponents[:k]), "minor certificate", p, k)


def check_translated_samples(m, L, p, A, B, matrix):
    """Evaluate the signed outer products on the two pieces of the sampling lattice."""
    h = p//6
    if 3*h + int(p % 6 == 5) <= L:
        return 0
    def retained(j):
        return j % 3 != p % 3 or j < p-3*m

    I = [i for i,a in enumerate(A) if retained(a)]
    J = [j for j,b in enumerate(B) if retained(b)]
    check(sorted([len(I),len(J)]) == [p//3,2*m], "trimmed rectangle",m,p)
    shift = F(p, 6)
    nodes = [F(n) - shift for n in range(h + 1, m + 1)]
    nodes.extend(F(n) for n in range(m + 1, L + 1))

    for i in I:
        for j in J:
            a,b = A[i],B[j]
            sampled = sum(E(a, t) * O(b, t) for t in nodes)
            check(mod(matrix[i][j] + sampled, p) == 0,
                  "translated interval", m, L, p, a, b)
    return len(I)*len(J)


def check_smith():
    lists = certificates = strict = lifted_entries = list_checks = 0
    mixed_classes = Counter()
    for m in range(2, 8):
        A, B = indices(m)
        L = 11*m//6
        scales = [(j, side, factor(j,other,L)) for side, own, other in ((1,A,B),(2,B,A))
                  for j in own]
        for p in primerange(3*m+1, 3*(L+m)+2):
            for j,side,scale in scales:
                if j % 3 == 0:
                    allowed = p <= 2*j or (side != p % 3 and p <= 3*m+j)
                elif j % 3 == p % 3:
                    allowed = p <= 3*L+j
                else:
                    allowed = p <= 3*L-j or 2*p <= 3*L+j
                check(scale % p or allowed, "denominator list",m,L,p,j,side)
                list_checks += 1
            if p >= 6*m:
                continue
            cover = sum(3*i >= p-3*m for i in range(1, m+1))
            for shift in (0, 1):
                # The first target forces a match at this p. The second is a control.
                gamma = 3 + F(9, 2)*(fermat(p)+shift)
                matrix = [[entry(a,b,L,gamma) for b in B] for a in A]
                ex = smith_exponents(matrix, p)
                negative = -sum(min(s, 0) for s in ex)
                positive = sum(max(s, 0) for s in ex)
                check(ex[0] >= -2 and negative <= 2*m+cover, "middle height", m, p)
                check(negative <= sum(scale % p == 0 for _,_,scale in scales), "list height", m, p)
                if shift == 0:
                    lower = max(0, 3*(p//6)+int(p % 6 == 5)-L)
                    check(sum(s > 0 for s in ex) >= lower, "rectangle", m, p)
                    strict += (lower > 0)
                    lifted_entries += check_translated_samples(m,L,p,A,B,matrix)
                    if negative and positive:
                        mixed_classes[p % 6] += 1
                if m == 2:
                    check_minor_sums(matrix, p, ex)
                    certificates += 1
                lists += 1
    check(strict and certificates and set(mixed_classes) == {1,5}, "missing Smith cases")
    # At p=3m+1 the two separate endpoint differences can both have poles.
    A, B = indices(4)
    boundary = [[entry(a, b, 4, 3 + F(9, 2)*fermat(13)) for b in B] for a in A]
    check(check_translated_samples(4, 4, 13, A, B, boundary) == 32,
          "boundary cancellation at p=3m+1")
    print(f"Denominator-list support checks: {list_checks}.")
    print(f"Middle Smith lists: {lists}; {certificates} certified by all minors; "
          f"{strict} positive rectangle bounds, {lifted_entries} translated entries.")
    print(f"Matching lists with both signs: {mixed_classes[1]} for p=1 mod 6, "
          f"{mixed_classes[5]} for p=5 mod 6.")


def check_interpolation():
    spectra = targets = anchors = residue_moments = 0
    examples = {}
    for m in range(2, 7):
        A, B = indices(m)
        L = 2*m
        raw = [[beta(a,b,L,F(3)) for b in B] for a in A]
        lam = [[coefficient(a,b)*((a % 3 != 0)-(b % 3 != 0)) if a != b else F(0)
                for b in B] for a in A]
        # Fractional squares occur once in D_A D_B, so its derivative there
        # is the product of the distances to the remaining roots, with multiplicity.
        xa = {a:F(a*a,9) for a in A}
        xb = {b:F(b*b,9) for b in B}
        roots = list(xa.values()) + list(xb.values())
        fractions = [F(j*j,9) for j in range(1,3*m+1) if j % 3]
        derivatives = [prod(t-x for x in roots if x != t) for t in fractions]
        ua = [[prod(t-x for j,x in xa.items() if j != a) for t in fractions] for a in A]
        ub = [[prod(t-x for j,x in xb.items() if j != b) for t in fractions] for b in B]
        for i,a in enumerate(A):
            for j,b in enumerate(B):
                residue_sum = sum(left*right/d for left,right,d in zip(ua[i],ub[j],derivatives))
                check(residue_sum == lam[i][j]/F(-2*a,3), "fractional residue moment",m,a,b)
                residue_moments += 1

        for p in primerange(9*m+1, 18*m):
            h, q3 = p//6, fermat(p)
            radius = abs(h-L)
            # Recover the two gluing constants and the common-node first derivatives.
            I = range(min(h, L)+1, max(h, L)+1)
            sign = 1 if h >= L else -1
            def resolvent(x, order):
                return sign*sum(2*n*pow((n*n-x) % p, -order, p) for n in I) % p
            for j in range(1, 3*m+1):
                x = mod(F(j*j, 9), p)
                # Work at the deliberately nonmatching target q3+1.
                g = T0(j, L)-T0(0, L)+(j % 3 != 0)*(3+F(9, 2)*(q3+1))
                check((mod(g, p)-resolvent(x, 1)+resolvent(0, 1)
                       -(j % 3 != 0)*mod(F(9, 2), p)) % p == 0, "two gluing constants", m, p, j)
                if j % 3 == 0:
                    check(mod(-F(3, 2*j)*beta(j, j, L, F(3)), p) == resolvent(x, 2),
                          "glued derivative", m, p, j)
            k0 = [[mod(x,p) for x in row] for row in raw]
            pencil = [[mod(F(9,2)*x,p) for x in row] for row in lam]
            check(rank_mod(pencil,p) == 2*m, "period matrix", m,p)
            # K(0)+(9/2)t Lambda has the same nullity as T_m-tI.
            large_spaces = []
            for t in range(p):
                shifted = [[(x+t*y) % p for x,y in zip(row,direction)]
                           for row,direction in zip(k0,pencil)]
                dimension = 2*m-rank_mod(shifted,p)
                if t != q3:
                    check(dimension <= 1, "nonmatching geometric multiplicity", m, p, t)
                if dimension > m:
                    large_spaces.append((t,dimension))
                targets += 1
            check(large_spaces == [(q3,2*m-radius)], "spectrum", m,p)
            if m == 4 and p in (43,47):
                examples[p] = large_spaces[0]
            spectra += 1
    check(examples == {43:(2,7), 47:(11,7)}, "printed spectra", examples)

    A, B = indices(4)
    gamma = 3 + F(9, 2)*2238
    example_matrix = [[entry(a, b, 8, gamma) for b in B] for a in A]
    determinant = rational_det(example_matrix)
    check(valuation(determinant, 43) == 7 and valuation(determinant, 97) == 0
          and determinant.numerator//43**7 % 43 == 22, "two-prime determinant witness")
    for p, expected_rank in ((43, 1), (97, 8)):
        matrix = [[mod(value, p) for value in row] for row in example_matrix]
        check(2238 % p == fermat(p) and rank_mod(matrix, p) == expected_rank,
              "one rational matrix at two matches", p)

    directions = {}
    for candidate in range(31):
        gamma = 3 + F(9, 2)*candidate
        matrix = [[entry(a, b, 8, gamma) for b in B] for a in A]
        exponents = smith_exponents(matrix, 31)
        check(exponents.count(-1) == 2, "two polar directions", candidate)
        directions[candidate] = sum(s > 0 for s in exponents)
    check([u for u, n in directions.items() if n > 4] == [17]
          and directions[17] == 5 and fermat(31) == 17, "singular quotient test")

    for p in primerange(61, 150):
        h = p//6
        m = (6*h+22)//23
        L = h-2*m
        A, B = indices(m)
        gamma = 3+F(9,2)*fermat(p)
        nodes = range(L+1,h+1)
        even = [[mod(E(a,n),p) for n in nodes] for a in A]
        odd = [[mod(O(b,n),p) for n in nodes] for b in B]
        samples = [[sum(x*y for x,y in zip(e,o)) % p for o in odd] for e in even]
        moment = [[mod(beta(a,b,L,gamma),p) for b in B] for a in A]
        check(samples == moment and rank_mod(moment,p) == 2*m, "square anchor",p)
        anchors += 1
    check(spectra and targets and anchors, "empty interpolation range")
    print(f"Fractional residue moments: {residue_moments}; square anchors: {anchors}; "
          f"spectra: {spectra} primes and {targets} targets.")
    print("T_4: eigenvalue 2 at p=43 and eigenvalue 11 at p=47, both of nullity 7.")
    print("The rank at target 2238 is 1 at 43 and 8 at 97. At 31 the Smith test recovers 17.")


def check_index_slides():
    """Use the original signed denominator lists T0 and beta for the Hermite data."""
    z = F(-1, 6)

    def k(t, v):
        return 1/(v-t)+1/(v+1+t)

    def dk(t, v):
        return -1/(v-t)**2-1/(v+1+t)**2

    values = slopes = central = 0
    for m in range(1, 8):
        for L in sorted({m, (3*m+1)//2, 2*m}):
            for c in (0, F(-2, 3)):
                gamma = 3+F(9, 2)*c
                g = [T0(j, L)+(j % 3 != 0)*gamma for j in range(3*m+1)]
                # The slide at -1/3 goes from label 1 to label 2 after squaring.
                v = F(-1, 3)
                check(g[2]-g[1] == k(z, v)-k(L, v), "central slide", m, L, c)
                central += 1
                for j in range(1, 3*m-2):
                    v = F(j, 3)
                    check(g[j+3]-g[j] == k(z, v)-k(L, v), "value slide", m, L, j)
                    values += 1
                    if j % 3 == 0:
                        # dH(v^2)/dv at integral v equals -K_jj.
                        diff = beta(j, j, L, gamma)-beta(j+3, j+3, L, gamma)
                        check(diff == dk(z, v)-dk(L, v), "confluent slide", m, L, j)
                        slopes += 1
    print(f"Pole-index slides: {values} positive, {central} central and {slopes} confluent.")


def check_finite_primitives():
    """Clear the rational functions by v^p-v and compare polynomials of degree <p."""
    count = 0
    for p in primerange(5, 45):
        h, z = p//6, -pow(6, -1, p)
        check((h-(z if p % 6 == 1 else -1-z)) % p == 0, "reflected endpoint", p)
        for L in sorted({0, 1, h, max(0, h-2), h+2, p//2, p-1-h, p, p+1}):
            samples = range(min(L, h)+1, max(L, h)+1)
            sign = 1 if L <= h else -1
            # At a simple pole a, multiplication by v^p-v gives minus its residue.
            # A summand with n=0 mod p is identically zero in F_p(v).
            numerator = [0] + [sign*pow(a, -1, p)*sum(n for n in samples if (n*n-a*a) % p == 0)
                               for a in range(1, p)]
            for a in range(p):
                target = (int(a == L % p)+int(a == (-1-L) % p)
                          -int(a == h)-int(a == (-1-h) % p))
                check((numerator[(a+1) % p]-numerator[a]-target) % p == 0,
                      "finite rational slide", p, L, a)
            count += 1
    print(f"Finite primitive: {count} identities in F_p(v), including both orientations and merged poles.")


def check_simple_pencils():
    """Alternating exact signs separate 2m real roots of a polynomial of degree at most 2m."""
    for m, L, cut in ((1, 1, [-2, 0, 5]), (2, 2, [-2, -F(3, 4), 0, 3, 5]),
                      (2, 4, [-2, -F(3, 4), 0, 3, 5]),
                      (3, 6, [-2, -1, F(-7154, 10000), 0, F(2913, 1000), 3, 5])):
        A, B = indices(m)
        def determinant(c):
            return exact_det([[beta(a, b, L, 3+F(9, 2)*c) for b in B] for a in A])
        signs = [determinant(c) for c in cut]
        check(len(cut) == 2*m+1 and all(x < y for x, y in zip(cut, cut[1:]))
              and all(s*t < 0 for s, t in zip(signs, signs[1:])), "simple real pencil", m, L)
        if m == 1:
            d0, d1, dn = determinant(0), determinant(1), determinant(-1)
            lead = (d1+dn-2*d0)/2
            check((d1-dn)/(2*lead) == -F(55, 18) and d0/lead == -F(161051, 54675),
                  "degree-two pencil")
            expected = [[F(11, 1620)*x for x in row] for row in ((288, -329), (-336, 162))]
            K0 = [[entry(a, b, 1, F(3)) for b in B] for a in A]
            slope = [[entry(a, b, 1, F(15, 2))-K0[i][j] for j, b in enumerate(B)]
                     for i, a in enumerate(A)]
            check( (all(sum(slope[i][k]*expected[k][j] for k in range(2)) == -K0[i][j]
                        for i in range(2) for j in range(2))) and exact_det(K0) == F(11**5, 1000),
                  "smallest original operator")
            for p in (7, 11):
                check(all(mod(expected[i][j], p) == (fermat(p) if i == j else 0)
                          for i in range(2) for j in range(2)), "smallest scalar reduction", p)
            # At p=19 the same monic polynomial becomes (c-1)^2 at a nonmatching target.
            M = [[mod(beta(a, b, L, F(15, 2)), 19) for b in B] for a in A]
            check(mod((d1-dn)/(2*lead), 19) == 17 and mod(d0/lead, 19) == 1
                  and rank_mod(M, 19) == 1 and fermat(19) == 18, "nonsimple modular root")
    print("Four characteristic-zero pencils have simple real roots; at p=19 a nonmatching root is double.")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def hankel_form(m, L, c):
    """Expand X^i/D_J in simple fractions, then apply the original entry functional."""
    A, B = indices(m)

    def partial_fractions(side):
        roots = [F(j*j, 9) for j in side]
        slopes = [prod(x-y for y in roots if y != x) for x in roots]
        return [[x**i/slope for x, slope in zip(roots, slopes)] for i in range(2*m)]

    left, right = partial_fractions(A), partial_fractions(B)
    gamma = 3 + F(9, 2)*c
    raw = [[F(-3, 2*a)*entry(a, b, L, gamma) for b in B] for a in A]
    mixed = [[dot(row, basis) for basis in right] for row in raw]
    return [[dot(basis, col) for col in zip(*mixed)] for basis in left]


def check_three_grids():
    """Check all three sums, exactly on an integer pole and by bounds on a mixed moment."""
    # For f(t)=2t/(t^2-1)^2 the sum over t=x,x+1,... telescopes exactly.
    def telescoped(x):
        return (1/(x-1)**2 + 1/x**2)/2

    first, second = telescoped(F(1, 6)), telescoped(F(5, 6))
    check(first == second, "reflection of shifted integer-pole sums")
    for L in (1, 2, 3):
        check(-entry(3, 3, L, 3)/2 == telescoped(F(L+1))-first, "exact three-grid moment", L)

    def sample(t):
        x = t*t
        return 2*t/((x-F(1, 9))*(x-F(4, 9))*(x-1)**2)

    end = 18
    integers = sum(sample(F(n)) for n in range(2, end+1))
    first, second = [sum(sample(n+F(r, 6)) for n in range(end)) for r in (1, 5)]
    # For t>=2 each factor t^2-r is at least 3t^2/4, so sample(t)<7/t^7.
    # Each omitted positive sum is at most 7*sum_{n>=end} n^-7.
    # The shifted sums form a convex combination, giving the same two-sided error.
    tail = F(7, 6*(end-1)**6)
    for c in (0, 2):
        # Classical rational bounds for pi, with squared bounds for sqrt(3).
        weights = [F(1, 2)+root*(c-log3)/(2*pi) for log3 in log3_bounds()
                   for root in (F(173205, 100000), F(173206, 100000))
                   for pi in (F(333, 106), F(355, 113))]
        check(0 < min(weights) <= max(weights) < 1, "three-grid weights", c)
        partial = [integers-w*first-(1-w)*second for w in (min(weights), max(weights))]
        value = hankel_form(1, 1, c)[0][0]
        check(min(partial)-tail < value < max(partial)+tail, "three-grid moment", c)
    print("Three-grid sums: three exact telescoping identities; mixed moment enclosed at c=0 and c=2.")


def check_real_forms():
    forms = 0
    for m in range(1, 4):
        n = 2*m
        A, B = indices(m)
        t = m+1
        denominator = prod(t*t-F(j*j, 9) for j in A+B)
        for c in (0, F(1, 2), 2):
            previous = None
            for L in (m, m+1):
                H = hankel_form(m, L, c)
                check(all(H[i][j+1] == H[i+1][j] for i in range(n-1) for j in range(n-1)),
                      "Hankel moments", m, L, c)
                if previous is not None:
                    check(all(H[i][j]-previous[i][j] == -2*t**(2*(i+j)+1)/denominator
                              for i in range(n) for j in range(n)), "integer grid increment", m, c)
                previous = H
                # A negative pivot and a negative definite Schur complement give negative inertia.
                while H:
                    pivot = H[0][0]
                    check(pivot < 0, "real pivot", m, L, c)
                    H = [[row[j]-row[0]*H[0][j]/pivot for j in range(1, len(H))]
                         for row in H[1:]]
                forms += 1

    # Inside (log(3)-pi/sqrt(3), log(3)+pi/sqrt(3)), L=m can still give both signs.
    H = hankel_form(2, 2, F(291, 100))
    u = [-2, 66, -61, 10]
    check(F(291, 100) < log3_bounds()[0]+F(333, 106)/F(173206, 100000), "interior target")
    check(H[0][0] == -F(11510916562701, 2921811200000) and
          dot(u, [dot(row, u) for row in H]) == F(45052422389281, 157777804800000),
          "indefinite boundary example")
    print(f"Real Hankel forms: {forms} negative definite; m=L=2, c=2.91 has both signs.")


def check_cardinal_weights():
    for m in range(1, 7):
        nodes = [F(6*i+r, 6) for i in range(m) for r in (1, 5)]
        s = [t*t for t in nodes]
        poles = [[F(j*j, 9) for j in side] for side in indices(m)]
        slopes = [prod(x-y for y in s if y != x) for x in s]
        residues = []
        for roots in poles:
            weights = [-prod(x-r for r in roots)/slope for x, slope in zip(s, slopes)]
            check(min(weights) > 0 and sum(weights) == sum(roots)-sum(s), "cardinal residues", m)
            residues.append(weights)
        b2 = [a*b/t for a, b, t in zip(residues[0], residues[1], nodes)]
        kernel = []
        for t in (F((3*m+1)//2), F((3*m+1)//2+1)):
            x = t*t
            S = prod(x-y for y in s)
            H = S*S/prod(x-r for roots in poles for r in roots)
            check(0 < H <= (x/(x-m*m))**2, "exterior product bound", m, t)
            cardinal = [S/((x-y)*slope) for y, slope in zip(s, slopes)]
            for j in range(2*m):
                check(dot(cardinal, (y**j for y in s)) == x**j, "cardinal interpolation", m, t, j)
            kernel.append(t*H*sum(b/(x-y)**2 for b, y in zip(b2, s)))
        check(0 < kernel[1] < kernel[0] < F(1, 6), "finite exterior kernel", m)
    print("Cardinal residues, interpolation, and exterior kernel bounds checked for m=1..6.")


def cyclic_product(a, b, modulus):
    """Convolution modulo X^ell-1. The sum of all ell powers vanishes in the nontrivial-root quotient."""
    ell = len(a)
    result = [0]*ell
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[(i+j) % ell] += x*y
    return [c % modulus for c in result]


def cyclic_power(base, exponent, modulus):
    result = [1]+[0]*(len(base)-1)
    while exponent:
        if exponent % 2:
            result = cyclic_product(result,base,modulus)
        base = cyclic_product(base,base,modulus)
        exponent //= 2
    return result


def det_mod(matrix, p):
    """Determinant over F_p, including its sign."""
    a = [list(row) for row in matrix]
    result = 1
    for j in range(len(a)):
        i = next((i for i in range(j,len(a)) if a[i][j] % p), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            result = -result
        result = result*a[j][j] % p
        inv = pow(a[j][j], -1, p)
        for i in range(j+1, len(a)):
            scale = a[i][j]*inv % p
            a[i] = [(x-scale*y) % p for x,y in zip(a[i],a[j])]
    return result


def folded_coefficients(poly, ell, branch):
    """Integer coefficient action of (2+D)W-2D sigma(W), before any reduction."""
    k = branch*pow(2,-1,ell) % ell
    sigma = [poly[2*j % ell] for j in range(ell)]
    return [2*poly[j]+poly[j-k]+poly[(j+k) % ell]
            -2*(sigma[j-k]+sigma[(j+k) % ell]) for j in range(ell)]


def transfer(poly, ell, p):
    return [c % p for c in folded_coefficients(poly, ell, p)]


def real_coordinates(poly, p):
    """Coordinates along X^j+X^-j after eliminating the sum of all ell powers."""
    ell = len(poly)
    check(all((poly[j]-poly[-j]) % p == 0 for j in range(1,ell)), "real subalgebra")
    return [(poly[j]-poly[0]) % p for j in range(1,(ell+1)//2)]


def fibonacci_mod(n, modulus):
    a, b = 0, 1
    for bit in bin(n)[2:]:
        even = a*(2*b-a) % modulus
        odd = (a*a+b*b) % modulus
        a, b = (even,odd) if bit == "0" else (odd,(even+odd) % modulus)
    return a


def fibonacci_quotient(p):
    chi = 1 if p % 5 in (1, 4) else -1
    fp2 = fibonacci_mod(p-chi, p*p)
    check(fp2 % p == 0, "Fibonacci divisibility", p)
    return chi, fp2//p


def transfer_determinant(level, p):
    """Multiply the signed doubling-cycle determinants over primitive factors d|level."""
    result = 1
    for d in range(3, level+1, 2):
        if level % d:
            continue
        degree = sum(gcd(j, d) == 1 for j in range(1, (d+1)//2))
        e = 1
        while pow(2, e, d) not in (1, d-1):
            e += 1
        sign = 1 if pow(2, e, d) == 1 else -1
        result = result*pow(1-sign*2**e, degree//e, p) % p
    return result


def check_level(ell, p):
    k = (ell-1)//2
    half, full = [0]*ell, [0]*ell
    for n in range(1,p):
        inv = pow(n,-1,p)
        full[n % ell] += inv
        if n <= p//2:
            half[n % ell] += inv
    b = [(half[j]+half[-j]-2*half[0]) % p for j in range(1,k+1)]

    # Independently expand (1-X)^p modulo p^2 to check U = ((1-X^p)-(1-X)^p)/p.
    lift = cyclic_power([1,-1]+[0]*(ell-2),p,p*p)
    for j in range(ell):
        check((int(j==0)-int(j==p % ell)-lift[j]-p*full[j]) % (p*p) == 0,
              "finite logarithm lift",ell,p,j)
    inverse = [0]*ell
    inv_ell = pow(ell,-1,p)
    for j in range(1,ell):
        inverse[p*j % ell] = -j*inv_ell % p
    V = cyclic_product(full,inverse,p)  # inverse of 1-X^p on all nontrivial ell-th roots
    v = real_coordinates(V,p)
    q = (pow(ell,p-1,p*p)-1)//p
    check(2*sum(v) % p == q, "cyclotomic norm",ell,p)
    check(real_coordinates(transfer(V,ell,p),p) == b, "half-interval transfer",ell,p)

    columns = []
    for j in range(1,k+1):
        basis = [0]*ell
        basis[j] = basis[-j] = 1
        columns.append(real_coordinates(transfer(basis,ell,p),p))
    expected = transfer_determinant(ell, p)
    determinant = det_mod(list(zip(*columns)),p)
    check(determinant == expected, "real transfer determinant",ell,p)
    if (ell,p) == (5,3):
        # The same map on the whole cyclotomic algebra is singular.
        whole = []
        for j in range(1,ell):
            basis = [0]*ell
            basis[j] = 1
            value = transfer(basis,ell,p)
            whole.append([(x-value[0]) % p for x in value[1:]])
        check(determinant != 0 and det_mod(whole,p) == 0, "real/full distinction")

    if p > ell:
        h, tail = divmod(p//2,ell)
        for j,bj in enumerate(b,1):
            direct = sum(pow(ell*n+j,-1,p)+pow(ell*n-j,-1,p)-2*pow(ell*n,-1,p)
                         for n in range(1,h+1))
            edge = -pow(j,-1,p)
            if tail < j:
                edge += pow(ell*h+j,-1,p)
            if tail >= ell-j:
                edge -= pow(ell*(h+1)-j,-1,p)
            check((direct-bj-edge) % p == 0, "endpoint correction",ell,p,j)
            if ell == 3:
                check((6*direct-6-9*q) % p == 0, "cubic level",p)
    if ell == 5 and p > 5:
        chi, fib = fibonacci_quotient(p)
        mean = sum(b)*pow(5,-1,p)
        difference = chi*(b[0]-b[1])
        check((mean-3*difference) % p == q and (mean+difference) % p == fib,
              "equation (five)",p)
        if p == 20771:
            check((q,fib,*b) == (0,17434,14097,20124), "base-five example")
    if ell % 3 == 0:
        cubic = sum(x if j % 3 else -2*x for j, x in enumerate(b, 1))
        check((2*cubic-3*fermat(p)) % p == 0, "cubic projection", ell, p)
    if ell in (9, 15):
        # Pull the folded vector back by the Frobenius class before applying fixed rows.
        ordered = [b[min(p*j % ell, -p*j % ell)-1] for j in range(1, k+1)]
        if ell == 9:
            check(dot((25, -8, 1, -14), ordered) % p == 0, "level-nine trace", p)
        else:
            ordinary = (-25, 13, -17, 12, -4, 13, 4)
            weighted = (-19, 7, -11, 10, -2, 9, 4)
            _, fib = fibonacci_quotient(p)
            check(dot(ordinary, ordered) % p == 0 and (dot(weighted, ordered)-5*fib) % p == 0,
                  "level-fifteen ordinary and Fibonacci traces", p)
    return determinant


def check_cyclotomic():
    cases = {(ell,p) for ell in (3,5,7,11,13,29) for p in primerange(3,74) if p != ell}
    cases.update(((29,113),(5,20771)))
    singular = {pair for pair in sorted(cases) if check_level(*pair) == 0}
    check(singular == {(11,3),(13,5),(29,5),(29,113)}, "real exceptions",singular)
    print(f"Cyclotomic transfers and determinants: {len(cases)} prime pairs, "
          f"{len(singular)} singular on the real subalgebra.")
    print("p=20771: q_p(5)=0, f_p=17434, (b_1,b_2)=(14097,20124).")


def check_composite_levels():
    cases = [(n, p) for n in (9, 15, 21, 27) for p in primerange(3, 53) if n % p]
    cases.append((15, 20771))
    singular = {pair for pair in cases if check_level(*pair) == 0}
    check(singular == {(27, 19)}, "composite determinant exceptions", singular)
    print(f"Composite transfers and cubic projections: {len(cases)} pairs, including the "
          "level-fifteen Fibonacci trace at p=20771 and singular level 27 at p=19.")


def log3_bounds():
    lower = 2*sum(F(1, (2*j+1)*2**(2*j+1)) for j in range(36))
    return lower, lower+F(8, 3*73*2**73)  # positive tail bounded by a geometric series


def check_one_cut_rectangles():
    """Test the same rectangle at a matching and a nonmatching rational target."""
    profiles = entries = 0
    strict_cases = set()
    for m in range(3, 9):
        cut = 7*m//4
        rows, cols = indices(m)
        for p in primerange(3*m+1, 6*m):
            ordinate = 3 + F(9, 2)*fermat(p)
            match = [[entry(a, b, cut, ordinate) for b in cols] for a in rows]
            other = [[entry(a, b, cut, ordinate + F(9, 4)) for b in cols] for a in rows]
            retained = {j for j in rows + cols if j % 3 != p % 3 or j < p-3*m}
            for i, a in enumerate(rows):
                for j, b in enumerate(cols):
                    if a in retained and b in retained:
                        change = other[i][j] - match[i][j]
                        check(change.denominator % p, "target change on retained rectangle", m, p, a, b)
                        entries += 1

            double_cover = sum(3*i >= p-3*m for i in range(1, m+1))
            for is_match, matrix in ((True, match), (False, other)):
                # Delete different row and column indices to also test nonprincipal cofactors.
                cofactor = [row[1:] for row in matrix[:-1]]
                for deleted, square in ((0, matrix), (1, cofactor)):
                    if not rational_det(square):
                        continue
                    orders = smith_exponents(square, p)
                    lower = max(0, p//3 + p//6 - cut - deleted)
                    integral = sum(s >= 0 for s in orders)
                    double = orders.count(-2)
                    height = -sum(min(0, s) for s in orders)
                    check(min(orders) >= -2 and double <= double_cover,
                          "double-pole cover", m, p, deleted)
                    check(integral >= lower and height == len(orders) + double - integral,
                          "denominator saving from interpolation", m, p, deleted)
                    if is_match:
                        check(sum(s > 0 for s in orders) >= lower, "matching directions", m, p, deleted)
                    if lower:
                        strict_cases.add((p % 6, is_match, deleted))
                    profiles += 1
    check(strict_cases == set(product((1, 5), (True, False), (0, 1))), "unexercised one-cut cases")
    print(f"Fixed cut 7m/4: {profiles} Smith profiles and {entries} integral target changes.")


def check_one_cut_areas():
    """Integrate the prime weight and the independent denominator bound with exact fractions."""
    u = F(7, 4)
    start, peak, end = 2*u, 6*u, 6*(u+2)
    def pos(value):
        return max(F(0), value)

    def weight(t):
        if t < 6:
            return pos(t/2-u)
        return pos(2-abs(t/6-u))

    def area(f, knots):
        return sum((b-a)*(f(a)+f(b))/2 for a, b in zip(knots, knots[1:]))

    # The original theorem only needs the regular matches with L=2m and one collision band.
    regular = area(lambda t: 2-abs(t/6-2), [F(6), F(12), F(24)])
    coarse = 12 + area(lambda t: 4-t/3, [F(3), F(6)]) + area(lambda t: 3-t/3, [F(6), F(9)])
    saving = area(lambda t: min(F(1), t-1, t/3), [F(1), F(3, 2), F(3)])
    check(regular == coarse == 21 and saving == F(5, 4), "two equal areas")
    check(saving/(2*24) == F(5, 192) > F(17, 720), "short proof of the original bound")
    for m in range(3, 51):
        for p in primerange(m+1, 3*m):
            if p <= 3:
                continue
            left, right = (Counter((j*j) % p for j in side) for side in indices(m))
            deficit = 2*m - sum((left & right).values())
            check(abs(deficit-min(m, p-m, F(p, 3))) <= F(1, 3),
                  "unpaired squares in the single collision band", m, p)
    print("Original theorem: both areas equal 21; unpaired squares save 5/4 and give density >=5/192.")

    breaks = [start, F(6), peak, end]
    total = area(weight, breaks)
    middle = area(lambda t: 4-t/3-pos(t/2-u), [F(3), start, F(6)])
    last = area(lambda t: 1+u-t/3, [F(6), 3*(1+u)])
    # Below 3m the cost is 9+(3/2)log(3), in units of m^2.
    constant = total - 9 - middle - last
    check((total, middle, last, constant) == (F(167, 8), F(95, 16), F(27, 32), F(163, 32)),
          "integrated one-cut weight and height")
    outside = area(weight, [start, F(6), F(13, 2)]) + area(weight, [F(39, 2), end])
    check(outside == F(71, 24), "triple window complement")

    r, s = peak/end, 6/end
    check(r+2*s == 1 and peak/3 == start and r*r+2*s*s == F(9, 25), "convexity scales")
    def interval(scale, t):
        return pos(end*scale-t)-pos(peak*scale-t)

    # Each difference is affine between the combined breakpoints, including the two tails.
    for t in sorted(set(breaks + [F(0), peak*r, peak*s, end*r, end*s, end+1])):
        hinges = pos(end-t)-2*pos(peak-t)-2*pos(6-t)+3*pos(start-t)
        check(6*weight(t) == hinges, "slope identity", t)
        check(interval(1, t)-interval(r, t)-2*interval(s, t) >= hinges,
              "convexity for an individual prime", t)
    tail = area(lambda t: end-t, [F(21), end])
    check(tail == F(9, 8), "natural density tail")
    log_lo, log_hi = log3_bounds()
    margin = constant - F(3, 2)*log_hi
    natural = (6*margin/(1-r*r-2*s*s)-tail)/((end-peak)*21)
    check(natural == (25*margin-3)/672 and natural > F(1237288529, 10**10),
          "one-cut lower relative natural density")
    check(margin/total > F(1650697756, 10**10) > (629-189*log_lo)/2576,
          "one-cut lower relative logarithmic density")
    check((margin-outside)/13 > F(1, 28), "one-cut triple window")
    print("Fixed cut 7m/4: exact areas and convexity give natural density >0.1237288529, "
          "logarithmic density >0.1650697756 and the factor-three window.")


def check_constants():
    """Integrate each affine piece by trapezoids. All arithmetic is rational."""
    def trapezoids(vertices):
        return sum((t-s)*(a+b)/2 for (s,a),(t,b) in zip(vertices,vertices[1:]))

    def margin_and_budget(u):
        k, s = 6*(1+2*u)/7, 3*(1+u)/2
        height = trapezoids([(3,F(3)),(k,4-k/3),(s,4+u-5*s/6),
                             (6,u-1),(3*(1+u),F(0))])
        left = trapezoids([(2*u,F(0)),(6,3-u),(6*u,F(2))])
        # Add 12-G = 9 + (3/2)log(3) below 3. Keep the logarithm separate.
        M0, B = left+12-(9+height), left+24
        check(M0 == (-71*u*u+258*u-93)/28 and B == -2*u*u+12*u+18,
              "integrated constants",u)
        return M0, B

    log_lo, log_hi = log3_bounds()
    def gap(u,d,log3):
        m0,b = margin_and_budget(u)
        return m0-3*log3/2-d*b+12*d*d/(2-d)

    def optimum(d):
        return (129-168*d)/(71-56*d)

    lo,hi = F(105373005,10**9),F(105373006,10**9)
    check(gap(optimum(lo),lo,log_hi)>0>gap(optimum(hi),hi,log_lo), "density")
    check(F(17096598,10**7)<optimum(hi)<optimum(lo)<F(17096599,10**7), "endpoint")
    m0,b = margin_and_budget(F(11,6))
    check(m0==F(727,144) and b==F(599,18), "fixed endpoint constants")
    check(m0-F(33,20)-b/10==F(17,240) and log_hi<F(11,10), "ten percent")
    print("Optimized bound certified in (0.105373005,0.105373006); u=11/6 already exceeds 10%.")


def check_every_scale():
    """Certify the constants in the paper's every-scale inequalities by interval arithmetic."""
    def mass(u, log3):
        return (-71*u*u+258*u-93)/28 - 3*log3/2

    def area(u):
        return -2*u*u+12*u+6

    lo, hi = log3_bounds()
    v = F(5, 3)
    for z in (lo, hi):
        value = mass(v, z)/area(v)
        check(value == (629-189*z)/2576 and F("0.16357231267") < value < F("0.16357231268"),
              "logarithmic density")

    def outside(u, a, R):
        # The chosen window enters on the middle slope and ends on the final slope.
        C, Q = 6*u, 6*u+12
        check(6 <= a < C < R*a < Q, "window endpoints", u, a, R)
        left, right = (12+a-C)/6, (Q-R*a)/6
        return area(u)-((C-a)*(left+2)+(R*a-C)*(2+right))/2

    # Set m=5x/36. Since the weight is at most 2, divide the surplus by 2*(36/5).
    a = F(36, 5)
    missing = outside(F(2), a, F(3))
    check(missing == F(14, 5) and hi < F(11, 10)
          and (mass(F(2), F(11, 10))-missing)/(2*a) == F(1, 28), "mass on every [x,3x]")
    for R, z, sign in ((F("2.8333640625"), lo, -1), (F("2.8333640627"), hi, 1)):
        u = (43*R*R-69)/(33*R*R-56*R+33)
        a = (R*(6*u+12)+6*u-12)/(R*R+1)
        # At the stated interior maximizer the derivative of mass minus outside vanishes.
        slope = (129-71*u)/14 - (2*u*(R*R-6*R+1)+24)/(R*R+1)
        curvature = -F(71, 14)-2*(R*R-6*R+1)/(R*R+1)
        check(slope == 0 and curvature < 0, "critical window maximum", R)
        check(F(5, 3) < u < 2 and sign*(mass(u, z)-outside(u, a, R)) > 0,
              "critical window bracket", R)
    print("Every-scale bounds: logarithmic >0.16357231267; "
          "critical ratio in (2.8333640625,2.8333640627), with [x,3x] log-mass coefficient >1/28.")


def check_natural_cover():
    """Integrate the finite cover exactly and test the comparison profile on its rational grid."""
    u_min = F(5, 3)
    log_lower, log_upper = log3_bounds()

    def mass_offset(u):
        return (-71*u*u+258*u-93)/28

    def weight(t, u):
        return max(F(0), min((t-2*u)/2, (t+12-6*u)/6, (6*u+12-t)/6))

    def positive_area(length, left, right):
        if left <= 0 and right <= 0:
            return 0
        if left >= 0 and right >= 0:
            return length*(left+right)/2
        return length*max(left, right)**2/(2*abs(left-right))

    a, r, h = F(1, 21), F(5, 11), F(3, 11)
    rows = [(F(1), u_min, 52), (F(99, 100), F(11, 6), 52),
            (r, u_min, 47), (h, u_min, 56)]
    for seed, numerator in ((r*r, 17), (h*r, 53), (h*h, 5)):
        rows.extend((seed*r**j, u_min, numerator) for j in range(9))
    terms = [(a*t, u, F(n, 200)) for t, u, n in rows]
    knots = {F(0), F(1)}
    for scale, u, _ in terms:
        knots.update(scale*t for t in (2*u, 6, 6*u, 6*u+12))
    knots = sorted(knots)
    values = [sum(b*weight(t/scale, u) for scale, u, b in terms) for t in knots]
    cost = F(0)
    for i, (x, y) in enumerate(zip(knots, knots[1:])):
        cap = int(y <= 1)
        cost += positive_area(y-x, values[i]-cap, values[i+1]-cap)
    supply = sum(b*scale*(mass_offset(u)-3*log_upper/2) for scale, u, b in terms)
    check(len(rows) == 31 and cost < F(44903429, 10**10) and supply > F(1275056043, 10**10)
          and supply-cost > F(12301526, 10**8), "31-term natural-density cover")
    check(F(2453, 13776)-F(9, 164)*log_upper > F(2, 17), "one-third natural-density cover")

    def primitive(z, u):
        return (max(0, z-2*u)**2*F(1, 4) - max(0, z-6)**2*F(1, 6)
                - max(0, z-6*u)**2*F(1, 6) + max(0, z-6*u-12)**2*F(1, 12))

    rho, left, right, low = F(41, 250), F(9, 19), F(25, 48), F("1.0984")
    grid = []
    for j in range(9):
        u = u_min+F(j, 24)
        total = -2*u*u+12*u+6-mass_offset(u)+3*low/2
        for i in range(205):
            v = F(i, 4)
            grid.append(total-primitive(v, u)-(1-rho)*primitive(left*v, u)+primitive(right*v, u))
    loss = (F(3, 8)/4**2+F(22, 24**2))/8
    check(low < log_lower and min(grid) == F(1327, 157500) > loss == F(71, 9216),
          "comparison profile over the full parameter rectangle")
    check(F(1, 6)+(1-rho)*left**2/6+right**2/2 < F(3, 8)
          and F(15, 14)+10+10*(1-rho)+2 < 22, "profile curvature")
    check(right-(1-rho)*left == F(749, 6000) < F(1, 8), "limit of the covering certificates")
    print("Natural density: one-third cover exceeds 2/17; 31-term cover exceeds 0.12301526. "
          "The 1845-point certificate bounds these covers by 749/6000.")


def check_projective_pencils():
    """Restrict the original rational moment form to the polynomial vanishing at each hit."""
    checked = 0
    for m, L, p in ((4, 8, 31), (4, 10, 29), (4, 8, 89), (1, 1, 13)):
        n = 2*m
        h, q = p//6, fermat(p)
        samples = list(range(min(h, L)+1, max(h, L)+1))
        sample_squares = {t*t % p for t in samples}
        collided = [F(j*j, 9) for j in range(1, 3*m+1) if mod(F(j*j, 9), p) in sample_squares]
        B = [F(1)]
        for y in collided:
            B = [a-y*b for a,b in zip([F(0)]+B,B+[F(0)])]
        dim = n-len(collided)

        def restrict(c):
            values = hankel_form(m, L, c)
            moments = [values[min(k,n-1)][k-min(k,n-1)] for k in range(2*n-1)]
            result = [mod(sum(a*b*moments[i+j+k] for i,a in enumerate(B) for j,b in enumerate(B)),p)
                      for k in range(2*dim-1)]
            return [[result[i+j] for j in range(dim)] for i in range(dim)]

        zero, one = restrict(F(0)), restrict(F(1))
        slope = [[b-a for a,b in zip(row0,row1)] for row0,row1 in zip(zero,one)]
        check(rank_mod(slope,p)==dim,"projective target coefficient",m,L,p)
        for c in range(p):
            matrix = [[(a+c*b) % p for a,b in zip(row,derivative)]
                      for row,derivative in zip(zero,slope)]
            nullity = dim-rank_mod(matrix,p)
            check(nullity==n-len(samples) if c==q else nullity <= 1,
                  "projective spectrum",m,L,p,c)
            checked += 1
    print(f"Projective pencils: {checked} targets, with zero, one-sided and two-sided pole collisions.")

def check_real_clusters():
    """Certify the paper's 48-dimensional example by exact symmetric elimination."""
    from math import gcd

    m, L = 24, 48
    A, B = indices(m)
    roots_a = [F(j*j, 9) for j in A]
    roots_b = [F(j*j, 9) for j in B]
    # Express the row basis D_A/(X-x_a) in the column basis D_B/(X-x_b).
    change = []
    for b, y in enumerate(roots_b):
        scale = prod(y-root for j, root in enumerate(roots_b) if j != b)
        change.append([prod(y-root for j, root in enumerate(roots_a) if j != a)/scale
                       for a in range(len(A))])

    def to_common_basis(raw):
        return [[dot(row, col) for col in zip(*change)] for row in raw]

    constant = to_common_basis([[F(-3, 2*a)*beta(a, b, L, F(3)) for b in B] for a in A])
    slope = to_common_basis([[F(-27, 4*a)*coefficient(a, b)*((a % 3 != 0)-(b % 3 != 0))
                              if a != b else F(0) for b in B] for a in A])

    def positive_index(c):
        form = [[x+c*y for x, y in zip(row, derivative)]
                for row, derivative in zip(constant, slope)]
        check(all(form[i][j] == form[j][i] for i in range(len(A)) for j in range(i)),
              "real spectral form is symmetric", c)
        scale = 1
        for row in form:
            for value in row:
                scale = scale//gcd(scale, value.denominator)*value.denominator
        a = [[int(scale*value) for value in row] for row in form]
        # Fraction-free symmetric elimination. Each pivot is a leading principal minor.
        previous = 1
        positive = 0
        for k in range(len(a)):
            pivot = a[k][k]
            check(pivot != 0, "nonzero leading minor in the finite example", c, k)
            positive += (pivot > 0) == (previous > 0)
            for i in range(k+1, len(a)):
                for j in range(i, len(a)):
                    value, remainder = divmod(pivot*a[i][j]-a[k][i]*a[k][j], previous)
                    check(remainder == 0, "exact determinant division", c, k)
                    a[i][j] = value
            previous = pivot
        return positive

    endpoints = [F(-71519, 100000), F(-71518, 100000), F(0),
                 F(291241, 100000), F(291242, 100000)]
    check([positive_index(c) for c in endpoints] == [20, 0, 0, 0, 20],
          "real cluster counts at m=24")
    print("48-dimensional real spectrum: 20 roots in each of two intervals of width 1/100000.")

def check_base2_transfer():
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def difference(a, k):
        def boundary(d):
            return sum(F(d, abs(d*i - 1))**k for i in range(2-a, a+1, 2))
        return boundary(2) - boundary(3)

    def loewner(a, b, target):
        if a == b:
            return -difference(a, 2) / (2*a)
        shift = 2*target*((a % 2) - (b % 2))
        return (difference(a, 1) - difference(b, 1) - shift) / (a*a - b*b)

    # K/a = -2 L is symmetric and has the inertia of the real symmetrization.
    check(-2*loewner(1, 2, 0) == F(43, 45), "Bachmann (2.2)")
    check(-2*loewner(1, 2, F(3, 7)) == F(121, 315), "target sign")
    for target in (F(0), F(3, 7), F(-100)):
        indices = [1, 3, 5, 7, 2, 4, 6, 8]
        matrix = [[-2*loewner(a, b, target) for b in indices] for a in indices]
        for a in indices:
            pivot = matrix[0][0]
            check(pivot > 0 if a % 2 else pivot < 0, "inertia", target, a)
            matrix = [[row[j] - row[0]*matrix[0][j]/pivot
                       for j in range(1, len(matrix))] for row in matrix[1:]]

    # Eliminate the whole scaled polar block, independently of the four residue rows.
    def schur_mod(matrix, count, p):
        for k in range(count):
            pivot = next((i for i in range(k, count) if matrix[i][k] % p), None)
            check(pivot is not None, "singular leading block", p, k)
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            inverse = pow(matrix[k][k], -1, p)
            for i in range(k+1, len(matrix)):
                mult = matrix[i][k]*inverse % p
                matrix[i] = [(x - mult*y) % p for x, y in zip(matrix[i], matrix[k])]
        return [row[count:] for row in matrix[count:]]

    # The first case contains both cancelled and reweighted samples. The second
    # adds an unsampled even pair. At 1093 the matching target is genuinely zero.
    kinds = set()
    entries = 0
    for m, p in [(8, 29), (11, 29), (3, 37), (2, 1093)]:
        n = 2*m
        samples = [t for t in range(2, p//2+1, 2) if 3*t > p]
        classes = {}
        for a in range(1, n+1):
            classes.setdefault(min(a, p-a), []).append(a)
        active = {u: group for u, group in classes.items() if len(group) == 2 or u in samples}
        polar = sorted(a for group in active.values() for a in group)
        regular = [a for a in range(1, n+1) if a not in polar]
        for u, group in active.items():
            kinds.add((len(group), u in samples, u % 2))
        scales = [max(n+a, 3*a if a % 2 == 0 else 0) for a in range(1, n+1)]
        check(polar == [a for a, bound in enumerate(scales, 1) if p <= bound], "height", m, p)
        q = (pow(2, p-1, p*p) - 1)//p
        check(p != 1093 or q == 0, "zero-target fixture")
        for delta in (0, 1):
            target = F(q + delta, p+1)  # A rational lift of q+delta with unit denominator.
            order = polar + regular
            matrix = [[mod(loewner(i, j, target) * p**((i in polar) + (j in polar)), p)
                       for j in order] for i in order]
            schur = schur_mod(matrix, len(polar), p)
            for i_row, i in enumerate(regular):
                for j_col, j in enumerate(regular):
                    expected = F(0)
                    if i != j:
                        expected = F(-2*delta*((i % 2) - (j % 2)), i*i-j*j)
                    for t in samples:
                        multiplicity = len(active.get(t, []))
                        weight = (2*t, 0, F(-2*t, 11))[multiplicity]
                        expected += F(weight, (i*i-t*t)*(j*j-t*t))
                    check(schur[i_row][j_col] == mod(expected, p), "Schur", m, p, delta, i, j)
                    entries += 1
            if delta == 0:
                pair_count = sum(len(group) == 2 for group in active.values())
                predicted = n - 2*pair_count - len(samples)
                if predicted >= 0:
                    # A square Cauchy sample matrix on the first r-s rows is invertible.
                    rank = len(regular) - predicted
                    tail = schur_mod(schur, rank, p)
                    check(all(value == 0 for row in tail for value in row), "positive Smith", m, p)
    check(kinds == {(1, True, 0), (2, True, 0), (2, False, 0), (2, False, 1)}, "four pole types")

    # Exact trapezoids on the affine pieces of the scale height and prime weight.
    def integral(vertices):
        return sum((b-a)*F(f+g, 2) for (a, f), (b, g) in zip(vertices, vertices[1:]))

    def height(y):
        return 2*(2+2*y + max(2+2*y, 6*y))

    def weight(t):
        return max(0, min(11*t/12 - 2, 2-t/12))

    height_cost = integral([(y, height(y)) for y in (F(0), F(1, 2), F(1))])
    left, peak, right = F(24, 11), F(4), F(24)
    total = integral([(t, weight(t)) for t in (left, peak, right)])
    surplus = total - height_cost
    check((height_cost, total, surplus) == (13, F(200, 11), F(57, 11)), "height and mass")
    window = surplus / (weight(peak)*right)
    check(window == F(57, 440) and window/(1-left/right) == F(57, 400), "natural density")
    check(surplus/total == F(57, 200), "logarithmic density")
    print(f"Base two: 3 exact inertias, all four pole types, {entries} Schur entries, "
          "and densities 57/400 and 57/200.")


# The odd grids use the same pole primitives for locators, logarithms and elimination.
def signed_class(j, level):
    return (j + level//2) % level - level//2


def prime_branch(p, level):
    residue = p % (2*level)
    return min(residue, 2*level - residue)


@lru_cache(None)
def short_sum(level, a, L):
    delta = F(a, level)
    return sum((1/(n + delta) + 1/(n - delta) - F(2, n)
                for n in range(1, L+1)), F(0))


@lru_cache(None)
def odd_primitive(j, level, endpoint, diagonal=False):
    r = signed_class(j, level)
    terms = [(1/(endpoint + i + F(r, level)), 1/(endpoint + 1 - i - F(r, level)))
             for i in range(1, (j-r)//level + 1)]
    if diagonal:
        check(r == 0, "double pole must be integral", j, level)
        return sum((x*x + y*y for x, y in terms), F(0))
    return sum((x-y for x, y in terms), F(0))


@lru_cache(None)
def odd_datum(j, level, L, branch):
    """Value g_j with every class offset gamma_a zero."""
    z = F(-branch, 2*level)
    return (odd_primitive(j, level, z) - odd_primitive(j, level, F(L))
            - short_sum(level, abs(signed_class(j, level)), L))


class OddPencil:
    """Original row-scaled pole matrix, with entries affine in the class offsets."""
    def __init__(self, level, m, L, branch, p=None):
        labels = range(1, level*m+1)
        self.rows = [j for j in labels if signed_class(j, level) >= 0]
        self.cols = [j for j in labels if signed_class(j, level) <= 0]
        self.entries = []
        z = F(-branch, 2*level)
        for i in self.rows:
            row = []
            for j in self.cols:
                if i == j:
                    base = odd_primitive(i, level, z, True) - odd_primitive(i, level, F(L), True)
                    weight = F(0)
                else:
                    weight = F(2*level*i, j*j-i*i)
                    base = weight*(odd_datum(i, level, L, branch) - odd_datum(j, level, L, branch))
                if p is not None:
                    base, weight = mod(base, p), mod(weight, p)
                row.append((base, weight, abs(signed_class(i, level)), abs(signed_class(j, level))))
            self.entries.append(row)

    def matrix(self, offsets):
        return [[base + weight*(offsets[a]-offsets[b]) for base, weight, a, b in row]
                for row in self.entries]


def replace_column(matrix, j, column):
    return [row[:j] + [value] + row[j+1:] for row, value in zip(matrix, column)]


def trace_value(m, L, c):
    def g(j):
        return odd_datum(j, 3, L, 1) + (j % 3 != 0)*(3 + F(9, 2)*c)
    return c + sum(2*g(3*i) - g(3*i-2) - g(3*i-1) for i in range(1, m+1))/(9*m)


def check_trace_values():
    count = 0
    for m, L in ((1,1), (2,2), (2,5), (3,4), (4,4)):
        rows, cols = indices(m)
        def raw(c):
            return [[beta(i, j, L, 3 + F(9, 2)*c) for j in cols] for i in rows]
        at_zero, at_one = raw(0), raw(1)
        slope = [[y-x for x,y in zip(left, right)] for left,right in zip(at_zero, at_one)]
        leading = rational_det(slope)
        check(leading != 0, "trace slope", m, L)
        for c in (F(0), F(-2, 7)):
            # Cramer's rule gives the diagonal of slope^(-1) K(c).
            trace = sum(rational_det(replace_column(slope, j, col)) for j, col in
                        enumerate(zip(*raw(c)))) / leading
            check(c - trace/(2*m) == trace_value(m, L, c), "trace from values", m, L, c)
            count += 1
    primes = primerange(7, 151)
    check(trace_value(1, 1, 0) == F(55, 36), "first normalized trace")
    for p in primes:
        h = p//6
        check(mod(trace_value(h, h, 0), p) == fermat(p), "diagonal trace at h", p)
    print(f"Trace from the original pencil: {count} rational checks; "
          f"a_1=55/36 and {len(primes)} prime residues.")


def trim_polynomial(coeffs):
    while coeffs and not coeffs[-1]:
        coeffs.pop()
    return coeffs


def divide_by_monic(coeffs, divisor, modulus=None):
    """Ascending coefficients; division in Z[X] or F_p[X]."""
    check(divisor and divisor[-1] == 1, "polynomial divisor must be monic")
    rem = trim_polynomial(list(coeffs))
    quotient = [0]*max(0, len(rem)-len(divisor)+1)
    while len(rem) >= len(divisor):
        shift = len(rem)-len(divisor)
        top = quotient[shift] = rem[-1]
        for j, value in enumerate(divisor):
            rem[shift+j] -= top*value
            if modulus is not None:
                rem[shift+j] %= modulus
        trim_polynomial(rem)
    return quotient, rem


def cyclotomic_integral_part(L, s):
    """Recover B_(L,s) by integrating the polynomial part of the signed error."""
    n, parity = divmod(L, 2)
    shift = 6*n - 2*s
    tail = 5+6*parity
    coeffs = [0]*(shift + 2*(2*s-1) + tail + 12*n + 1)
    # t^shift (1-t^2)^(2s-1) [1+t^4-t^tail(1+t^(12n))].
    for j in range(2*s):
        coefficient = (-1)**j * comb(2*s-1, j)
        for exponent, sign in ((0, 1), (4, 1), (tail, -1), (tail+12*n, -1)):
            coeffs[shift+2*j+exponent] += sign*coefficient
    quotient, rem = divide_by_monic(coeffs, [1, 0, 1, 0, 1])
    # Multiply the proposed Phi_3 and Phi_6 logarithmic derivatives by 3D_6.
    check([3*r for r in rem] == [(-3)**s*r for r in (1, 2, -1, 4)],
          "cyclotomic proper fraction", L, s)
    integral = sum((F(value, i+1) for i,value in enumerate(quotient)), F(0))
    return F(2*(-1)**(s+1), 3**s)*integral


def check_binomial_brackets():
    lo, hi = log3_bounds()
    evaluations = residues = 0
    for L in range(2, 16):
        n = L//2
        primes = primerange(6*L+1, 6*L+6)
        values = {}
        for s in range(1, 3*n):
            # T0 differs from the normalized data by a common constant killed by the stencil.
            total = F(0)
            for j in range(-s, s+1):
                i = 3*n+j
                weight = (-1 if j % 2 else 1)*comb(2*s, s+j)
                total += weight*(T0(i, L) + 3*(i % 3 != 0))
            value = values[s] = total/3**(s+1)
            check(value == cyclotomic_integral_part(L, s), "integrated rational part", L, s)
            check(hi < value if s % 2 else value < lo, "signed binomial error", L, s)
            evaluations += 1
            for p in primes:
                check(mod(value, p) == fermat(p), "binomial quotient", L, s, p)
                residues += 1
        check(values[2*n] < lo < hi < values[2*n-1], "two-sided bracket", L)
        if L == 2:
            lower, upper = values[2], values[1]
            check((lower, upper) == (F(271897,249480), F(8467,7560)), "printed bracket")
            observed = [(mod(lower,p), mod(upper,p)) for p in (13,17)]
            check(observed == [(8,8), (10,10)], "printed bracket residues")
            print(f"Binomial bracket at L=2: {lower} < log(3) < {upper}; residues 8 and 10.")
    print(f"Binomial checks: {evaluations} exact integral remainders and rational log bounds; "
          f"{residues} prime residues.")


def endpoint_correction(level, a, branch):
    return -F(1, a) + (F(2, 2*a-branch) if 2*a > branch else 0)


def half_contrasts(level, p):
    half = [0]*level
    for n in range(1, (p+1)//2):
        half[n % level] += pow(n, -1, p)
    return [(half[a] + half[-a] - 2*half[0]) % p for a in range(1, (level+1)//2)]


def monic_gcd_mod(a, b, p):
    a, b = a[:], trim_polynomial(b[:])
    while b:
        inv = pow(b[-1], -1, p)
        b = [c*inv % p for c in b]
        _, remainder = divide_by_monic(a, b, p)
        a, b = b, remainder
    return a


def cofactor_readout(pencil, level, a, p):
    """The determinants are sampled at integers, without using the true coordinate."""
    rows = [i for i,j in enumerate(pencil.rows) if abs(signed_class(j,level)) in (0,a)]
    cols = [i for i,j in enumerate(pencil.cols) if abs(signed_class(j,level)) in (0,a)]
    size = len(rows)
    points = list(map(F, range(size)))
    samples = []
    for t in range(size):
        offsets = [0]*(level//2+1)
        offsets[a] = t
        matrix = pencil.matrix(offsets)
        samples.append([[matrix[i][j] for j in cols] for i in rows])
    common = []
    for i in range(size):
        for j in range(size):
            determinants = [det_mod([row[:j]+row[j+1:] for row in mat[:i]+mat[i+1:]], p)
                            for mat in samples]
            coeffs = interpolate(points, determinants)
            common = monic_gcd_mod(common, [mod(x,p) for x in coeffs], p)
    degree = len(common)-1
    check(1 <= degree < p, "cofactor gcd degree", level, a, p, common)
    root = -common[-2]*pow(degree, -1, p) % p
    check(common == [comb(degree,j)*pow(-root,degree-j,p) % p for j in range(degree+1)],
          "cofactor gcd pure power", level, a, p)
    return root, degree


def check_locator_vectors(pencil, level, m, L, p, true):
    """At (7,2,4,71) the three fractional classes have common error 1."""
    h = p//(2*level)
    nodes = [mod(F(j,level)**2,p) for j in pencil.cols]
    derivatives = [prod(x-y for y in nodes if y != x) for x in nodes]
    factors = [n*n % p for n in range(min(h,L)+1, max(h,L)+1)]
    factors += [i*i % p for i in range(1,m+1) for _ in range(2)]
    matrix = pencil.matrix([0]+[u+1 for u in true[1:]])

    def coefficients(power, roots):
        # Right basis D_B/(X-x_j). Evaluate X^power times the locator denominator.
        return [(pow(x,power,p)*prod(x-y for y in roots)*pow(d,-1,p)) % p
                for x,d in zip(nodes,derivatives)]

    dimension = len(nodes)-len(factors)
    vectors = [coefficients(i,factors) for i in range(dimension)]
    check(dimension == 3 and rank_mod(vectors,p) == dimension
          and all(dot(row,v) % p == 0 for row in matrix for v in vectors),
          "explicit locator kernel",level,m,L,p)
    # Omit one copy of the last integer factor; the missing derivative is detected.
    weakened = coefficients(0,factors[:-1])
    check(any(dot(row,weakened) % p for row in matrix), "integer locator multiplicity",p)


def check_odd_locators():
    cases = [(3,2,2,17), (5,3,6,61), (5,2,5,43), (7,2,4,59), (7,2,4,71), (9,2,4,89)]
    count = 0
    signs = set()
    for level, m, L, p in cases:
        branch = prime_branch(p, level)
        k, h = level//2, p//(2*level)
        N, r = (k+1)*m, abs(h-L)
        check(m <= L and p > max(2*level*m, level*(L+m+1)) and r <= N, "regular grid")
        raw = half_contrasts(level, p)
        true = [0]+[mod(level*(x + endpoint_correction(level,a,branch)),p)
                    for a,x in enumerate(raw,1)]
        check(true == [0]+[mod(short_sum(level,a,h),p) for a in range(1,k+1)],
              "correct arithmetic offsets", level, p)
        pencil = OddPencil(level, m, L, branch, p)
        exhaustive = (level,m,p) == (5,3,61)
        errors = product(range(p) if exhaustive else range(3), repeat=k)
        large = Counter()
        for trial in errors:
            differences = (0,) + trial
            offsets = [u+v for u,v in zip(true,differences)]
            observed = N-rank_mod(pencil.matrix(offsets),p)
            agreement = max(Counter(differences).values())
            predicted = 2*m*agreement-N-r
            signs.add((predicted > 0)-(predicted < 0))
            if predicted >= 0:
                check(observed == predicted, "locator equality", level, p, differences)
            else:
                check(observed <= min((k+2)//2,-predicted), "locator bound", level, p, differences)
            if exhaustive:
                e1, e2 = trial
                on_line = e1 == 0 or e2 == 0 or e1 == e2
                check((observed > 2) == on_line, "three-line locus", p, trial)
                if observed > 2:
                    large[observed] += 1
            count += 1
        if exhaustive:
            check(raw == [54,21] and large == {9:1, 3:3*(p-1)}, "three-line multiplicities")
        if (level,p) == (7,71):
            check_locator_vectors(pencil,level,m,L,p,true)
            root, degree = cofactor_readout(pencil,level,2,p)
            check(root == true[2], "cofactor coordinate", p, root, true)
            print(f"Level-seven cofactor gcd: (T-{root})^{degree} over F_{p}.")
    check(signs == {-1,0,1}, "all three locator cases")
    print(f"Odd-level locator: {count} targets, including the full 61-by-61 level-five plane; "
          "one vertex of corank 9 and 180 other points of corank 3.")


def paired_coordinates(level, L, branch):
    """Interpolate the integer values of g^0, then subtract the two fractional values."""
    b, k = L//2, L//4
    points = [F(b+j) for j in range(-k, k+1)]
    values = [odd_datum(level*int(n), level, L, branch) for n in points]
    interpolant = interpolate(points, values)
    corrected = []
    for a in range(1, level//2+1):
        delta = F(a, level)
        prediction = evaluate(interpolant,b+delta) + evaluate(interpolant,b-delta)
        actual = odd_datum(level*b+a, level,L,branch) + odd_datum(level*b-a, level,L,branch)
        corrected.append((prediction-actual)/(2*level) - endpoint_correction(level,a,branch))
    return corrected


@lru_cache(None)
def norm_readout(level, branch):
    """Rational weights of -2 Tr B_s^{-1} on all nonidentity roots, also at composite level."""
    columns = []
    for j in range(1,level//2+1):
        basis = [0]*level
        basis[j] = basis[-j] = 1
        image = folded_coefficients(basis, level, branch)
        columns.append([image[a]-image[0] for a in range(1,level//2+1)])
    # Each signed basis vector has real trace -1. Solve B_s^t w = (2,...,2).
    leading = rational_det(columns)
    check(leading, "ordinary folding operator", level, branch)
    rhs = [2]*len(columns)
    return [rational_det(replace_column(columns,j,rhs))/leading for j in range(len(columns))]


def fifth_readouts(corrected, chi):
    b1, b2 = corrected
    mean, diff = (b1+b2)/5, b1-b2
    return mean-3*chi*diff, chi*mean+diff


def odd_series_bounds(ratio, factor, terms=220):
    """Enclose factor * sum ratio^j / (2j+1) by its positive geometric tail."""
    lower = factor*sum(ratio**j/(2*j+1) for j in range(terms))
    return lower, lower+factor*ratio**terms/((2*terms+1)*(1-ratio))


def check_paired_logarithms():
    finite = real = 0
    fifth_unit = odd_series_bounds(F(1,5), F(2,5))  # 2 log(phi)/sqrt(5)
    for level in (3,5,7,9,15):
        u = F(level-1, level+1)
        log_bounds = odd_series_bounds(u*u, 2*u)
        for branch in range(1,level,2):
            if gcd(branch,level) != 1:
                continue
            weights = norm_readout(level, branch)
            for L in (16,33,48):
                coords = paired_coordinates(level,L,branch)
                radius = F(1, 10**(L//3))
                norm = dot(weights, coords)
                for end in log_bounds:
                    check(abs(norm-end) < radius, "ordinary norm interval", level, branch, L)
                if level == 5:
                    chi = 1 if branch == 1 else -1
                    q, unit = fifth_readouts(coords,chi)
                    check(q == norm and all(abs(unit-end) < radius for end in fifth_unit),
                          "ordinary Fibonacci logarithm", L, chi)
                real += 1
        for p in primerange(8*level+1, 224):
            L, branch = p//(2*level), prime_branch(p,level)
            if gcd(p,level) != 1:
                continue
            coords = paired_coordinates(level,L,branch)
            check([mod(x,p) for x in coords] == half_contrasts(level,p),
                  "interpolated half sums", level, p)
            q = (pow(level,p-1,p*p)-1)//p
            check(mod(dot(norm_readout(level,branch),coords),p) == q, "finite norm", level,p)
            if level == 5:
                chi, fib = fibonacci_quotient(p)
                q5, unit = fifth_readouts(coords,chi)
                check(mod(q5,p) == q and mod(unit,p) == chi*fib % p, "finite fifth readouts", p)
            finite += 1
    q, unit = fifth_readouts(paired_coordinates(5,4,3),-1)
    check((q, unit) == (F(166153562262299,103145394924000), F(44470277911403,103145394924000)),
          "printed paired rational numbers")
    check([(mod(q,p),mod(unit,p)) for p in (43,47)] == [(42,4),(46,31)], "printed paired residues")
    print(f"Paired logarithms at levels 3,5,7,9,15: {real} rational norm bounds, 6 fifth-unit bounds, "
          f"{finite} prime specializations; fifth-level L=4 gives (42,4) at 43 and (46,31) at 47.")


def check_eliminant():
    level, m, L, branch, c = 5, 2, 16, 3, 3588
    chi = -1
    pencil = OddPencil(level, m, L, branch)
    def offsets(t):
        return [0, F(5,8)*((15+chi)*t+(5-chi)*c)+5*chi,
                F(5,8)*((15-chi)*t+(5+chi)*c)+F(5*(5-4*chi),6)]
    constant = pencil.matrix(offsets(0))
    at_one = pencil.matrix(offsets(1))
    slope = [[v-u for u,v in zip(row, other)] for row, other in zip(constant,at_one)]
    scale = 1
    for matrix in (constant,slope):
        for row in matrix:
            for coeff in row:
                scale = scale // gcd(scale,coeff.denominator) * coeff.denominator
    # Clear the whole pencil once. Each determinant includes its full integer content.
    rows = [pencil.rows.index(j) for j in (1,2,5,6)]
    points = list(map(F,range(5)))
    polys = []
    for labels in ((3,4,5,8),(3,4,5,9)):
        cols = [pencil.cols.index(j) for j in labels]
        values = [rational_det([[scale*(constant[i][j]+t*slope[i][j]) for j in cols] for i in rows])
                  for t in points]
        coeffs = interpolate(points,values)
        check(len(coeffs) == 5 and coeffs[-1] and all(x.denominator == 1 for x in coeffs),
              "integer quartic in the original normalization",labels)
        polys.append([int(x) for x in coeffs])
    sylvester = [[0]*j + poly + [0]*(3-j) for poly in polys for j in range(4)]
    resultant = rational_det(sylvester)
    check(resultant and resultant.denominator == 1, "nonzero integer resultant")
    decimal = str(abs(resultant.numerator)).encode("ascii")
    check(len(decimal) == 1553 and sha256(decimal).hexdigest() ==
          "3498d03a99bf4eab07609e57f7c5301ca20cb34c9db4aa38d25d8536209c7e01",
          "exact unnormalized two-minor resultant")
    for p, expected_f in ((163,160),(167,44)):
        sign, f = fibonacci_quotient(p)
        check(sign == chi and f == expected_f and p//10 == L and
              c % p == (pow(5,p-1,p*p)-1)//p, "two-prime specialization",p)
        check(scale % p and all(mod(x,p) == 0 for row in pencil.matrix(offsets(f)) for x in row)
              and valuation(resultant,p) == 16, "two-prime rank and valuation",p)
    print("Two level-five quartic minors at c=3588: 1553-digit integer resultant; "
          "v_163 = v_167 = 16 with both contents retained.")


def check_ternary_entropy():
    probabilities = [F(1,3), F(1,3), F(1,9), F(1,9), F(1,9)]
    primes = primerange(5,251)
    for p in primes:
        lifts = [mod(x,p*p) for x in probabilities]
        numerator = (1-sum(pow(x,p,p*p) for x in lifts)) % (p*p)
        check(numerator % p == 0 and numerator//p == mod(F(4,3)*fermat(p),p),
              "five-outcome finite entropy",p)
    print(f"Five-outcome entropy: {len(primes)} direct lifts modulo p^2 gave (4/3) q_p(3).")



def check_spectral_heights():
    """Read the discriminant from the original pencil and check its local weights."""
    spectra = prime_cases = repeated = 0
    for m in range(1, 5):
        A, B = indices(m)
        size = 2*m
        points = [F(j) for j in range(size+1)]
        values = [rational_det([[entry(a, b, 5*m, 3+F(9, 2)*c) for b in B] for a in A])
                  for c in points]
        polynomial = interpolate(points, values)
        f = [a / polynomial[-1] for a in polynomial]
        derivative = [j * f[j] for j in range(1, size+1)]
        # Columns are all admissible monomial shifts. The absolute determinant is the discriminant.
        shifts = [[0]*j + poly + [0]*(count-1-j)
                  for poly, count in ((f, size-1), (derivative, size)) for j in range(count)]
        discriminant = abs(rational_det(shifts))
        common = 1
        for coeff in f:
            common = common // gcd(common, coeff.denominator) * coeff.denominator
        check(discriminant and (common**(2*size-2)*discriminant).denominator == 1,
              "integral discriminant after clearing coefficients", m)
        for p in primerange(18*m+1, 42*m):
            quotient = fermat(p)
            k = size-abs(p//6-5*m)
            translated = [sum(f[j]*comb(j, i)*quotient**(j-i) for j in range(i, size+1))
                          for i in range(size+1)]
            check(all(not value or valuation(value, p) >= max(k-i, 0)
                      for i, value in enumerate(translated)), "translated determinant ideal", m, p)
            check(valuation(discriminant, p) >= k*(k-1), "spectral discriminant weight", m, p)
            repeated += k >= 2
            prime_cases += 1
        spectra += 1
    check(F(2*6*2**3, 3) == 32 and repeated > 0, "squared tent integral")
    print(f"Intrinsic spectral height: {spectra} exact discriminants and {prime_cases} prime weights, "
          f"including {repeated} repeated-root cases.")


def check_scalar_bands():
    """Evaluate the scalar lifts using the original thirds node primitives."""
    def lift(nodes, probe, L, U):
        # Labels are three times the ordinates, so squared differences are integral.
        roots = [(3*n)**2 for n in range(L+1, U+1)]
        x = probe**2
        def J(t):
            return prod(t-j*j for j in nodes)
        def D(t):
            return prod(t-r for r in roots)
        weights = []
        for j in nodes:
            derivative = prod(j*j-k*k for k in nodes if k != j)
            weights.append(F(J(x)*D(j*j), D(x)*(x-j*j)*derivative))
        check(sum(weights) == 1, "scalar band centering", L, U, probe)
        def apply(f):
            return f(probe) - sum(w*f(j) for j,w in zip(nodes, weights))
        for r in roots:
            check(apply(lambda j: F(1, r-j*j)) == 0, "scalar band zero", L, U, r)
        slope = apply(lambda j: int(j % 3 != 0))
        def reading(cut):
            return -F(2, 9)*apply(lambda j: odd_datum(j, 3, cut, 1) + 3*(j % 3 != 0))/slope
        value = reading(L)
        check(all(reading(cut) == value for cut in range(L+1, U+1)), "cut invariance", L, U)
        return value

    lo, hi = log3_bounds()
    readings = brackets = 0
    for m in (1, 2, 4, 7):
        nodes = [j for j in range(1, 3*m) if j % 3]
        primes = primerange(6*m+1, 18*m)
        for a in range(m+1):
            value = lift(nodes, 3*a, m, 3*m-1)
            check(all(mod(value, p) == fermat(p) for p in primes), "factor-three scalar", m, a)
            readings += len(primes)
            if m == 1 and a == 0:
                check(value == F(-2101,2430), "first factor-three scalar")

    for A,d in ((1,2), (2,4), (5,3), (10,8)):
        L = A+d+2
        U = L+d
        nodes = [3*i for i in range(A,A+d+1)]
        lower, upper = [sum(lift(nodes, 3*(A+e)+r, L, U) for r in (1,2))/2 for e in (0,1)]
        check(lower < lo < hi < upper, "scalar band brackets", A, d)
        primes = primerange(6*L+1, 6*U+6)
        for p in primes:
            check(mod(lower, p) == mod(upper, p) == fermat(p), "common band residue", A, d, p)
        brackets += 1
        readings += 2*len(primes)
    print(f"Scalar bands: {readings} prime readings and {brackets} certified rational brackets.")


def check_padic_bridge():
    """Compare independent cyclotomic, harmonic and Morita evaluations modulo p^r."""
    cuts = 0
    cases = ((3, 5, 1), (3, 11, 3), (3, 17, 2), (5, 3, 3),
             (5, 7, 3), (5, 11, 3), (9, 5, 2), (15, 7, 2), (29, 113, 1))
    for M, p, r in cases:
        q = p**r
        # (y^(q/p)-1)/q = log_p(y)/p mod q for y = 1 mod p.
        inverse = [0]*M
        for j in range(M):
            inverse[p*j % M] = (M-1-j)*pow(M, -1, q*q)
        power = cyclic_power([1, -1]+[0]*(M-2), p, q*q)
        lift = cyclic_power(cyclic_product(power, inverse, q*q), q//p, q*q)
        nums = [(lift[-1]+int(j == 0)-v) % (q*q) for j,v in enumerate(lift)]
        check(all(n % q == 0 for n in nums), "depleted logarithm divisibility", M,p,r)
        V = [n//q for n in nums]

        def recip(x):
            v = mod(F(x), q)
            return pow(v, -1, q) if v % p else 0

        # Integer differences from G(0), G'(0). The slope table is used only for p>3.
        g, gp = [0], [0]
        for n in range(q):
            u = recip(n)
            g.append((g[-1]+u) % q)
            gp.append((gp[-1]-u*u) % q)
        for j in range(M):
            check((M*(V[0]-V[j])-g[mod(F(j,M),q)]) % q == 0, "digamma Fourier table", M,p,r,j)

        for s in range(1, M, 2):
            if gcd(M,s) != 1:
                continue
            N = q*(s*pow(q,-1,2*M) % (2*M))
            half = [0]*M
            for n in range(1, (N+1)//2):
                half[n % M] += recip(n)
            b = [(half[j]+half[-j]-2*half[0]) % q for j in range(1,(M+1)//2)]
            check(b == real_coordinates(folded_coefficients(V,M,N),q), "prime-power fold", M,p,r,s)
            cuts += 1
        if M == 3 and p >= 11:
            m,L,z = (1,2,F(-1,6)) if p == 11 else (2,3,F(-1,6))
            ell = (pow(3,(p-1)*(q//p),q*q)-1)//q
            def potential(t, v):
                return g[mod(1+t+v,q)]+g[mod(1+t-v,q)]-2*g[mod(1+t,q)]
            for j in range(1,3*m+1):
                v = F(j,3)
                datum = odd_datum(j,3,L,1) + (j % 3 != 0)*(3+F(9,2)*ell)
                check((potential(z,v)-potential(F(L),v)-mod(datum,q)) % q == 0,
                      "Morita node", p,r,j)
            for i in range(1,m+1):
                def slope(t):
                    return (gp[mod(1+t+i,q)]-gp[mod(1+t-i,q)])*pow(2*i,-1,q)
                target = (odd_primitive(3*i,3,F(L),True)-odd_primitive(3*i,3,z,True))/(2*i)
                check((slope(z)-slope(F(L))-mod(target,q)) % q == 0, "Morita slope", p,r,i)
    for p,r,expected in ((11,2,(40,5)), (11,3,(40,126)), (20771,2,(9990851,308861433))):
        q,chi = p**r, (1 if p % 5 in (1,4) else -1)
        ell = (pow(5,(p-1)*(q//p),q*q)-1)//q
        fib = fibonacci_mod((p-chi)*(q//p),q*q)
        check(fib % q == 0 and (ell,(chi*fib//q) % q) == expected, "fifth digits", p,r)
    for M in (29,87):
        # At 113 each individual fold is singular. The joint rows separate inputs.
        k,p = (M-1)//2,113
        rows = []
        for j in range(1,k+1):
            basis = [0]*M
            basis[j] = basis[-j] = 1
            rows.append([c for s in (1,M-2)
                         for c in real_coordinates(folded_coefficients(basis,M,s),p)])
        check(rank_mod([row[:k] for row in rows],p) < k and
              rank_mod([row[k:] for row in rows],p) < k and rank_mod(rows,p) == k,
              "two singular folds recover every coordinate", M,p)
    print("Prime-power circular logs, {} folds, Morita nodes and slopes, and fifth digits checked.".format(cuts))


def check_fractional_diagonal():
    """Use the existing verifier's F, mod, E, O, rank_mod and cyclic_product."""
    def bernoulli(n, x):
        values = []
        for j in range(n+1):
            values.append(x**j-sum(comb(j+1,i)*v for i,v in enumerate(values))/(F(j+1)))
        return values[-1]

    chi = {3: (0,1,-1), 5: (0,1,-1,-1,1)}
    cases = ((3,5,1,2),(3,5,3,2),(3,7,2,2),(3,11,2,2),(5,7,2,3),(5,11,1,3),
             (5,3,2,5))
    for f,p,r,d in cases:
        q = p**r
        half, full = [0]*f, [0]*f
        for j in range(1,q):
            if j % p:
                term = pow(j,-d,q)
                full[j % f] += term
                if 2*j < q:
                    half[j % f] += term
        inv = [0]*f
        for j in range(f):
            inv[j*q % f] = (f-1-j)*pow(f,-1,q)
        V = cyclic_product(full,inv,q)
        a = q*pow(2,-1,f) % f
        sigma = [V[2*j % f] for j in range(f)]
        diff = [half[j]-(-1)**d*half[-j]-2*V[j]-V[j-a]-V[(j+a)%f]
                +2**d*(sigma[j-a]+sigma[(j+a)%f]) for j in range(f)]
        check(all((t-diff[0]) % q == 0 for t in diff), "weight-d fold",f,p,r,d)
        fourier = sum(t*chi[f][j] for j,t in enumerate(V)) % q
        n = (p-1)*(q//p)+1-d
        bn = f**(n-1)*sum(c*bernoulli(n,F(j,f)) for j,c in enumerate(chi[f]) if c)
        moment = -(1-chi[f][p%f]*p**(n-1))*bn/n
        check(mod(moment,q) == fourier, "Euler factor and Teichmuller twist",f,p,r,d)
        if f == 3:
            def sq(j):
                return pow(j,-2,q) if j % p else 0
            J = 9*sum(sq(3*j+1)-sq(3*j-1) for j in range(1,q//6+1))
            H = sum(sq(j) for j in range(1,q//3+1))
            check((2*J-54+27*fourier) % q == 0 and
                  (9*fourier-2*chi[3][q%3]*H) % q == 0, "thirds endpoints",p,r)

    count = 0
    for m,p in ((2,19),(2,31),(3,29),(3,37),(3,53)):
        L,h,z = 2*m,p//6,F(-1,6)
        nodes = [j for j in range(1,3*m) if j%3]
        B = mod(bernoulli(p-2,F(1,3)),p)
        short = sum(E(1,n)*O(1,n) for n in range(1,L+1))
        def diag(j,t):
            s = 1 if j%3 == 1 else -1
            return sum((t+i+F(s,3))**-2+(t+1-i-F(s,3))**-2
                       for i in range(1,(j-s)//3+1))
        def pencil(a,b):
            if a == b:
                s = 1 if a%3 == 1 else -1
                return diag(a,z)-diag(a,F(L))+s*(27-F(3,2)*B-short)
            def prim(j):
                return odd_primitive(j,3,z)-odd_primitive(j,3,F(L))
            return F(6*a,b*b-a*a)*(prim(a)-prim(b))
        K = [[mod(pencil(a,b),p) for b in nodes] for a in nodes]
        for i,a in enumerate(nodes):
            for j,b in enumerate(nodes):
                sample = sum(E(a,n)*O(b,n) for n in range(min(h,L)+1,max(h,L)+1))
                check(K[i][j] == mod(F(sample)*(1 if h>=L else -1),p), "transport",m,p,a,b)
        check(rank_mod(K,p) == abs(h-L), "matching rank",m,p)
        for shift in range(1,p):
            trial = [row[:] for row in K]
            for i,a in enumerate(nodes):
                trial[i][i] -= mod(F(3,2)*shift*(1 if a%3==1 else -1),p)
            check(rank_mod(trial,p) >= len(nodes)-1,"wrong target",m,p,shift)
        count += p-1
    print("Fourier moments at weights 2, 3 and 5, seven prime-power folds, "
          "five Bernoulli pencils and {} wrong targets checked.".format(count))


def check_quadratic_density():
    from fractions import Fraction as F
    from functools import lru_cache
    from math import isqrt

    def require(test, *details):
        if not test:
            raise ArithmeticError(details)

    def primes(n):
        return [p for p in range(5, n + 1)
                if all(p % j for j in range(2, isqrt(p) + 1))]

    def indices(m):
        return [j for j in range(1, 3*m) if j % 3]

    def free(j, L, p):
        if (j + p) % 3 == 0:
            return 3*L - p < j < 2*p - 3*L
        return j < p - 3*L

    @lru_cache(None)
    def primitive(j, t):
        r = 1 if j % 3 == 1 else -1
        simple = square = F(0)
        for i in range(1, (j-r)//3 + 1):
            left = 1 / (t + i + F(r, 3))
            right = 1 / (t + 1 - i - F(r, 3))
            simple += left - right
            square += left**2 + right**2
        return simple, square

    def matrix(m, L, b):
        J = indices(m)
        j_sum = sum((F(3, 3*n+1)**2 - F(3, 3*n-1)**2
                     for n in range(1, L+1)), F(0))
        values = {}
        diagonal = {}
        for j in J:
            s_z, q_z = primitive(j, F(-1, 6))
            s_L, q_L = primitive(j, F(L))
            r = 1 if j % 3 == 1 else -1
            values[j] = s_z - s_L
            diagonal[j] = q_z - q_L + r*(27 - F(3, 2)*b - j_sum)
        return [[diagonal[a] if a == k else
                 F(6*a, k*k-a*a)*(values[a]-values[k])
                 for k in J] for a in J]

    def residue(x, p):
        return x.numerator * pow(x.denominator, -1, p) % p

    def rank_mod_p(rows, p):
        a = [[residue(x, p) for x in row] for row in rows]
        rank = 0
        for col in range(len(a[0])):
            pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
            if pivot is None:
                continue
            a[rank], a[pivot] = a[pivot], a[rank]
            inv = pow(a[rank][col], -1, p)
            for i in range(rank + 1, len(a)):
                scale = a[i][col]*inv % p
                for k in range(col, len(a[i])):
                    a[i][k] = (a[i][k] - scale*a[rank][k]) % p
            rank += 1
        return rank

    charges = nested = anchors = count_cases = 0
    for m in range(2, 61):
        J = indices(m)
        for p in primes(6*m):
            if p <= 2*m:
                continue
            for L in range(m, m+3):
                unmarked = [j for j in J if free(j, L, p)]
                charged = 2*(len(J) - len(unmarked))
                bound = 8*m-2*p if p <= 3*m else 4*m-F(2*p, 3)
                # Finite allowance for the three endpoints and progression rounding.
                require(charged <= bound+12, "charge count", m, L, p, charged)
                count_cases += 1
        if m > 12:
            continue
        for L in range(m, m+3):
            for b in (F(0), F(-5,7)):
                K = matrix(m, L, b)
                for p in primes(6*m):
                    if p <= 2*m or b.denominator % p == 0:
                        continue
                    scales = [1 if free(j, L, p) else p for j in J]
                    for i, row in enumerate(K):
                        for k, x in enumerate(row):
                            require((x*scales[i]*scales[k]).denominator % p,
                                    "uncleared entry", m, L, p, b, J[i], J[k])
                            charges += 1
        for p in primes(18*m+18):
            h = p//6
            if p <= 3*m:
                continue
            # Faulhaber at floor(p/3), with the sign from reflection.
            chi = 1 if p % 3 == 1 else -1
            b = 2*chi*sum(pow(n, -2, p) for n in range(1, p//3+1)) % p
            if p < 6*m:
                small = matrix(h, h, b)
                require(all(residue(x, p) == 0 for row in small for x in row),
                        "nonzero retained block", m, p)
                nested += 1
            if h//3 == m:
                L = h-2*m
                require(rank_mod_p(matrix(m, L, b), p) == 2*m,
                        "singular anchor", m, L, p)
                anchors += 1

    tent = sum((right-left)*(low+high)/2 for left, right, low, high in
               ((F(18,5), F(6), 0, 2), (F(6), F(18), 2, 0)))
    height = sum(F(right-left, 2)*(low+high) for left, right, low, high in
                 ((0,2,4,4), (2,3,4,2), (3,6,2,0)))
    require((tent, height, (tent-height)/36) == (F(72,5), 14, F(1,90)),
            "prime mass and height")
    require(charges and nested and anchors and count_cases, "missing coverage")
    print(f"Bernoulli pencil: {count_cases} charge counts, {charges} scaled entries, "
          f"{nested} middle blocks, {anchors} square anchors; nested-square surplus {tent-height}.")


def check_word_counts():
    """Read the prime digit independently from words, harmonic sums, and a Bernoulli polynomial."""
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    trinomials = [1, 1]
    for n in range(1, 13**3):
        value, remainder = divmod((2*n+1)*trinomials[n] + 3*n*trinomials[n-1], n+1)
        check(remainder == 0, "central trinomial recurrence", n)
        trinomials.append(value)
    for n in range(24):
        direct = sum(comb(n, 2*j)*comb(2*j, j) for j in range(n//2+1))
        check(trinomials[n] == direct, "word coefficient", n)

    # Bernoulli polynomials at X=1/3 from B_j(X+1)-B_j(X)=j X^(j-1).
    bernoulli = []
    for n in range(max(primes)-1):
        earlier = sum(comb(n+1, j)*bj for j, bj in enumerate(bernoulli))
        bernoulli.append(F(1, 3)**n - earlier/F(n+1))
    tower_cases = 0
    for p in primes:
        chi = 1 if p % 3 == 1 else -1
        b = mod(bernoulli[p-2], p)
        h = a = weighted = 0
        for k in range(1, p):
            inverse = pow(k, -1, p)
            h = (h+inverse) % p
            term = comb(2*k, k)*h
            a = (a+term) % p
            weighted = (weighted+term*inverse) % p
        check((a+chi*fermat(p)) % p == 0 and (3*weighted-chi*b) % p == 0,
              "central-binomial harmonic identities", p)
        for k in range(1, 4 if p <= 13 else 3):
            n = p**k
            balanced, remainder = divmod(trinomials[n]-trinomials[n//p], n*n)
            check(remainder == 0 and (6*balanced-chi**k*b) % p == 0,
                  "balanced words modulo the next power", p, k)
            modulus = n*p
            all_words = (pow(3, n, modulus)-pow(3, n//p, modulus)) % modulus
            check(all_words % n == 0 and all_words//n == 3*fermat(p) % p,
                  "prime-power rotation classes", p, k)
            tower_cases += 1
    check((trinomials[11]-1)//121 == 212, "balanced count at 11")

    # Sun's opposite example. Keep an extra digit until the last, nonunit division.
    p = 205129
    check(all(p % k for k in range(2, 454)), "prime in the opposite example")
    check(fermat(p) == 85644 and sum(pow(k, -2, p) for k in range(1, p//3+1)) % p == 0,
          "Fermat and Bernoulli residues at 205129")
    modulus = p**5
    previous, current = 1, 1
    for n in range(1, p-1):
        following = ((2*n+1)*current + 3*n*previous)*pow(n+1, -1, modulus) % modulus
        previous, current = current, following
    value, remainder = divmod(((2*p-1)*current + 3*(p-1)*previous) % modulus, p)
    check(remainder == 0 and value == 1 + 79027*p**3,
          "balanced words, exactly three factors of 205129")

    g = 3+F(9, 2)*44
    matrix = [[mod(entry(a, b, 1, g), 121) for b in (2, 3)] for a in (1, 3)]
    check(matrix == [[44, 110], [110, 110]], "original pencil modulo 121")
    reduced_det = (matrix[0][0]*matrix[1][1]-matrix[1][0]*matrix[0][1])//121
    check((reduced_det+5) % 11 == 0, "two Smith valuations equal one")
    check(mod(F(-2101, 2430), 1331) == 1254 and
          (2*242 - 242**2)//11 % 1331 == 44, "third digits of band and Morita values")
    print("Trinomial and all-word towers at {} prime powers, paired binomial sums, "
          "both Smith factors at 11, and the opposite example at 205129 checked.".format(tower_cases))


def check_rotation_classes():
    """Count primitive ternary necklaces and monic irreducibles independently."""
    for degree, total, balanced in ((5, 48, 10), (7, 312, 56)):
        divisors = [coeffs + (1,) for d in range(1, degree//2+1)
                    for coeffs in product(range(3), repeat=d)]
        necklaces = weight_zero = irreducibles = 0
        for coeffs in product(range(3), repeat=degree):
            if all(coeffs < coeffs[j:]+coeffs[:j] for j in range(1, degree)):
                necklaces += 1
                if sum(coeffs) == degree:  # The letter weights are -1, 0, 1.
                    weight_zero += 1
            polynomial = coeffs + (1,)
            if all(divide_by_monic(polynomial, factor, 3)[1] for factor in divisors):
                irreducibles += 1
        check((necklaces, weight_zero, irreducibles) == (total, balanced, total),
              "primitive rotation classes and monic irreducibles", degree)
    print("At lengths 5 and 7, primitive rotation counts match 48 and 312 irreducibles; "
          "the weight-zero counts are 10 and 56.")


def check_enlarged_quadratic():
    """Check the retained quadratic block, its colliding entries, and the density weights."""
    from fractions import Fraction as F
    from itertools import combinations
    from math import comb

    def check(condition, *context):
        if not condition:
            raise ArithmeticError(context)

    def residue(value, modulus):
        return value.numerator * pow(value.denominator, -1, modulus) % modulus

    def sign(j):
        return 1 if j % 3 == 1 else -1

    def primitive(j, t):
        """Return S_j, T_j and the derivative of S_j at t."""
        r = sign(j)
        s, t2, slope = F(0), F(0), F(0)
        for i in range(1, (j-r)//3 + 1):
            x = 1 / (t+i+F(r, 3))
            y = 1 / (t+1-i-F(r, 3))
            s += x-y
            t2 += x*x+y*y
            slope += y*y-x*x
        return s, t2, slope

    m = 8
    z = F(-1, 6)
    collisions = set()
    for p in (19, 23):
        h = p//6
        nodes = [j for j in range(1, 3*m) if j % 3
                 and ((j+p) % 3 == 0 or j < p-3*h)]
        check(len(nodes) == m+h+int(p % 6 == 5), "retained count", p)
        b = 2*sign(p)*sum(pow(n, -2, p) for n in range(1, p//3+1)) % p
        short = sum(F(9, (3*n+1)**2)-F(9, (3*n-1)**2) for n in range(1, h+1))

        # Bernoulli recurrence, then B_{p-2}(x)/2 at every residue.
        bernoulli = [1]
        for n in range(1, p-1):
            total = sum(comb(n+1, k)*bernoulli[k] for k in range(n))
            bernoulli.append(-total*pow(n+1, -1, p) % p)
        discrete = [sum(comb(p-2, k)*bernoulli[k]*pow(x, p-2-k, p)
                        for k in range(p-1))*pow(2, -1, p) % p for x in range(p)]
        check(2*discrete[pow(3, -1, p)] % p == b, "Bernoulli target", p)
        for x in range(p):
            check((discrete[(x+1) % p]-discrete[x]) % p == (-pow(x, p-3, p)) % p,
                  "Bernoulli primitive", p, x)

        def even_sum(v):
            v = residue(v, p)
            return discrete[(1+h+v) % p] + discrete[(1+h-v) % p]

        shifts, slopes = {}, {}
        for j in nodes:
            r = sign(j)
            s, t2, slopes[j] = primitive(j, F(h))
            sz, tz, _ = primitive(j, z)
            check((sz, tz) == primitive(j, h-F(p, 6))[:2], "reflection", p, j)
            shifts[j] = sz-s
            check(residue(slopes[j], p) == (even_sum(F(j, 3))-even_sum(F(r, 3))) % p,
                  "derivative", p, j)
            check(residue(tz-t2+r*(27-F(3, 2)*b-short), p) == 0, "diagonal", p, j)

        for a, j in combinations(nodes, 2):
            numerator = shifts[a]-shifts[j]
            check(residue(numerator+F(p, 6)*(slopes[a]-slopes[j]), p*p) == 0,
                  "endpoint Taylor sign", p, a, j)
            if (a*a-j*j) % p == 0:
                collisions.add((p, a, j))
                check(residue(numerator, p*p) == 0, "collision numerator", p, a, j)
            check(residue(F(6*a, j*j-a*a)*numerator, p) == 0, "off-diagonal", p, a, j)
    check({(19, 1, 20), (23, 1, 22)} <= collisions, "difference and sum collisions")

    def tent(t):
        return max(F(0), min((t-2)/2, (18-t)/6))

    area = F(6-2, 2)*2 + F(18-6, 2)*2
    height = 8 + F(4+2, 2) + 3*F(2+0, 2)
    for t in (F(2), F(7, 2), F(6)):
        check(tent(t)+tent(3*t) == 2, "overlap", t)
    check((area-height)/(2*18*(1-F(1, 3))) == F(1, 12), "natural density")
    check((area-height)/area == F(1, 8), "logarithmic density")
    def cutoff_bound(x):
        return (F(3, 2)-(18-x)**2/24)/x

    for x in (F(6), F(15), F(17), F(18)):
        check(cutoff_bound(x) == F(3, 2)-12/x-x/24, "geometric tail area", x)
    check(cutoff_bound(F(17)) == F(35, 408) and 12*24 == 2*12**2,
          "stationary cutoff at 12 sqrt(2)")
    check((F(3, 2)-F(85786, 10**6))**2 > 2 > (F(3, 2)-F(85787, 10**6))**2,
          "optimized Bernoulli density bracket")
    print("Enlarged quadratic anchors: both prime branches, {} collisions; "
          "density constants 3/2 - sqrt(2) and 1/8.".format(len(collisions)))


def check_second_bernoulli_digit():
    """Two independent finite evaluations of the Bernoulli and Coleman digits at 205129."""
    p = 205129
    q = p*p
    h = (p-1)//3
    degree = p-2
    first = sum(pow(a, degree-1, q) for a in range(1, h+1)) % q
    second = (first+sum(pow(a, degree-1, q) for a in range(h+1, 2*h+1))) % q
    check((second, first) == (7201463803, 36915014840), "Bernoulli power sums")
    polynomial = degree*(second-2*first)*pow(3, -1, q) % q
    check(polynomial == 11413*p, "second digit of the rational polynomial")

    # The two cubic embeddings give conjugate versions of the same normalized moment.
    roots = [pow(g, p*(p-1)//3, q) for g in (2, 3, 5)]
    root = next(x for x in roots if x != 1)
    second_order = [0, 0, 0]
    third_order = [0, 0, 0]
    for a in range(1, p):
        inv = pow(a, -1, q)
        second_order[a % 3] = (second_order[a % 3]+inv**2) % q
        third_order[a % 3] = (third_order[a % 3]+inv**3) % q
    for x in (root, root*root % q):
        check((1+x+x*x) % q == 0, "primitive cubic root modulo p^2")
        a2 = sum(coef*pow(x, k, q) for k, coef in enumerate(second_order)) % q
        a3 = sum(coef*pow(x, k, q) for k, coef in enumerate(third_order)) % q
        moment = (a2*pow(1-x, -1, q)-2*p*h*a3) % q
        readout = 18*moment*pow(x-pow(x, -1, q), -1, q) % q
        check(readout == 144604*p, "second Coleman digit")
    print("Power sums and both cubic embeddings at 205129: rational Bernoulli "
          "digit 11413 and Coleman digit 144604.")


def check_bernoulli_weight_interpolation():
    """Recover the inverse-square moment from finitely many positive moments at every tested precision."""
    cases = [(5,1),(5,2),(5,3),(7,1),(7,2),(7,3),(11,2),(13,2),(19,3)]
    b = []
    for n in range(max(r*(p-1) for p,r in cases)):
        earlier = sum(comb(n+1, j)*value for j, value in enumerate(b))
        b.append(F(1, 3)**n - earlier/F(n+1))
    for p,r in cases:
        modulus = p**r
        chi = 1 if p % 3 == 1 else -1
        moments = F(0)
        for j in range(1, r+1):
            n = j*(p-1)-1
            projected = -2*F(3**(n-1), n)*b[n]
            moments += (-1)**(j-1)*comb(r,j)*(1-chi*p**(n-1))*projected
        # The same digit from the original half-interval square-pole sum.
        def square_inverse(a):
            return 0 if a % p == 0 else 9*pow(a, -2, modulus)
        short = sum(square_inverse(3*t+1)-square_inverse(3*t-1)
                    for t in range(1, modulus//6+1))
        check(mod(9*moments, modulus) == mod(F(2, 3)*(27-short), modulus),
              "Bernoulli weight interpolation", p, r)
    p = 205129
    modulus = p*p
    h, n = (p-1)//3, 2*p-3
    s1 = sum(pow(k, n-1, modulus) for k in range(1, h+1)) % modulus
    s2 = (s1 + sum(pow(k, n-1, modulus) for k in range(h+1, 2*h+1))) % modulus
    check(n*(s2-2*s1)*pow(3, -1, modulus) % modulus == 22462*p,
          "Bernoulli polynomial of adjacent interpolation degree")
    check((2*11413-2*22462*pow(3,-1,p)) % p == 144604, "Bernoulli pair at 205129")
    print("Positive Bernoulli moments interpolate {} prime-power readings; "
          "the adjacent degree verifies the Coleman digit at 205129.".format(len(cases)))


def check_sharp_quadratic_cover():
    from fractions import Fraction as F

    def require(ok, message):
        if not ok:
            raise ArithmeticError("Sharp quadratic cover: " + message)

    def tent(t):
        return max(0, min((t-2)/2, (18-t)/6))

    def cost(z):
        return 6 + F(99,4)*z + F(540,13)*z*z

    def eta_polynomial(z):
        return 11520*z*z + 6864*z - 169

    # Work in the basis 1,eta with eta^2=(169-6864*eta)/11520.
    def multiply(left, right):
        a, b = left
        c, d = right
        return (a*c + F(169,11520)*b*d,
                a*d + b*c - F(6864,11520)*b*d)

    def at_eta(*coefficients):
        value = (F(0), F(0))
        for c in reversed(coefficients):
            a, b = multiply(value, (0, 1))
            value = (a+c, b)
        return value

    lo, hi = F(236,10000), F(237,10000)
    require(eta_polynomial(lo) < 0 < eta_polynomial(hi), "positive root enclosure")
    require(hi < F(3,125) and 1 + 2*hi < F(9,8), "contact enclosure")
    require((3+18*hi)**2 < 12*cost(lo)
            and 12*cost(hi) < (18*(F(1,2)+lo))**2, "cutoff placement")
    # sqrt(141)=(480*eta+143)/13 and d=1/8-21*eta/13.
    radical = at_eta(11, F(480,13))
    require(multiply(radical, radical) == (141, 0), "radical for eta")
    sharp = at_eta(F(1,8), -F(21,13))
    require(tuple((97*(i == 0)-7*t)/160 for i,t in enumerate(radical)) == sharp,
            "stated density coefficient")
    positive_root = at_eta(F(11,8), F(60,13))
    require(multiply(positive_root, positive_root) == at_eta(2, F(33,4), F(180,13)),
            "lower bound radical")
    require(multiply(sharp, at_eta(3887, 12480, 11520)) == at_eta(338, 1014, 2448),
            "attaining density at the outer tangent")

    # Check each type of endpoint, all geometric-series coefficients, and both costs.
    z, A = F(1,48), F(1,9)
    r = [F(1,3)**i for i in range(10)]
    c = [F(1,2)+z*t for t in r]
    scales = [A*t*weight for t,weight in zip(r, c)]
    for j in range(len(r)-1):
        a, b = scales[j:j+2]
        require(3*b < a < 9*b, "only adjacent tents overlap")
        left, right = 2*a, 18*b
        for t in (left, (left+right)/2, right):
            require(c[j]*tent(t/a)+c[j+1]*tent(t/b) == 1, "plateau")
        height = 2*z*r[j]
        left_width = 4*A*z*r[j]**2
        right_width = 12*A*z*r[j]**2
        require(6*a-right == left_width and c[j]*tent((6*a+right_width)/a) == 1,
                "peak base")
        require((left_width+right_width)*height/2 == 16*A*z*z*r[j]**3,
                "peak area")
    def geometric(k):
        return 1/(1-F(1,3)**k)
    forced = 2*A*(geometric(1)/4 + z*geometric(2) + z*z*geometric(3))
    excess = 16*A*z*z*geometric(3)
    tail = (18*scales[0]-1)**2/(12*A)
    require(excess == F(216,13)*A*z*z and
            forced-excess-tail == 3*c[0]-1/(12*A)-A*cost(z), "integrated costs")

    # Normalize r_i=1 by homogeneity. The contact difference has degree at
    # most two in each of z,x, so the 3-by-3 rational grid proves the identity.
    def coefficients(r, z):
        t = r*z
        return (r*(F(21,8)+F(63,52)*t),
                r*r*(F(63,16)+F(189,52)*t+F(567,520)*t*t))

    def parabola(r, z, x):
        h, k = coefficients(r, z)
        return x*x/2-h*x+k

    for z in map(F, (0, 1, 2)):
        for x in map(F, (0, 1, 2)):
            difference = (parabola(3,z,9*x) - 4*parabola(1,z,3*x)
                          + 3*parabola(F(1,3),z,x) - 3*x*x)
            require(difference == 21*(x-1-2*z)**2, "stationary contact")
    # Upon clearing the common linear denominator, the tangent formulas are
    # quadratic in z, so three points also verify them polynomially.
    for z in map(F, (0, 1, 2)):
        h, k = coefficients(1, z)
        hh, kk = coefficients(3, z)
        slope = (kk-k)/(hh-h) - (hh+h)/2
        e, s = slope+h, slope+hh
        require(e-F(27,8) == 27*z*(48*z+13)/(13*(24*z+13)), "right tangent point")
        require(9-s == 3*(169-4992*z-11520*z*z)/(104*(24*z+13)),
                "left tangent point")
        require(parabola(1,z,e)-slope*e == parabola(3,z,s)-slope*s,
                "common tangent")
    require(169-4992*hi-11520*hi*hi > 0, "left endpoint order for all contacts")
    for inner in (0, 1):
        for middle in (0, 1):
            for outer in (0, 1):
                curvature = 81*outer - 36*middle + 3*inner - 6
                require((curvature > 0) == bool(outer), "convexity sign")
    print("Sharp Bernoulli tent: exact lower and upper constants, overlap areas, "
          "contact polynomials, tangent endpoints and curvature signs verified.")


if __name__ == "__main__":
    check_collisions()
    check_smith()
    check_one_cut_rectangles()
    check_one_cut_areas()
    check_interpolation()
    check_index_slides()
    check_finite_primitives()
    check_simple_pencils()
    check_three_grids()
    check_real_forms()
    check_cardinal_weights()
    check_cyclotomic()
    check_composite_levels()
    check_constants()
    check_every_scale()
    check_natural_cover()
    check_projective_pencils()
    check_real_clusters()
    check_base2_transfer()
    check_trace_values()
    check_binomial_brackets()
    check_odd_locators()
    check_paired_logarithms()
    check_eliminant()
    check_ternary_entropy()
    check_spectral_heights()
    check_scalar_bands()
    check_padic_bridge()
    check_fractional_diagonal()
    check_quadratic_density()
    check_word_counts()
    check_rotation_classes()
    check_enlarged_quadratic()
    check_second_bernoulli_digit()
    check_bernoulli_weight_interpolation()
    check_sharp_quadratic_cover()
