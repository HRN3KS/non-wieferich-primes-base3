"""Exact checks for the common Fermat-quotient matrix at any integer base a >= 2.

Run inside the repository with Python 3.10 or newer. The adjacent base5 module
supplies elementary rational polynomial arithmetic; no third-party dependency
is used. Moment entries are stored in the monomial basis.
"""
from fractions import Fraction as F
from math import comb, factorial, gcd, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'base5'))
from verify_base5_common_matrix import (CommonMatrix, determinant, difference, evaluate,
    interpolate, monomial_difference, power_sums, primes_below, residue)


def quotient(base, p):
    return (pow(base, p-1, p*p)-1)//p


def short_kernel(base):
    coefficients = {}
    for k in range(1, base//2+1):
        multiplicity = 1 if 2*k == base else 2
        for j in range(k):
            pole = F(j, k)
            coefficients[pole] = coefficients.get(pole, F(0)) + F(multiplicity, k)
    return coefficients


def boundary_constant(base, s):
    total = F(0)
    for k in range(1, base//2+1):
        multiplicity = 1 if 2*k == base else 2
        total += sum(F(multiplicity*base, k*s-base*j)
                     for j in range(1, k*s//base+1))
    return total


def simple_fractions(point, poles, weights):
    return sum((w/(point-x) for x, w in zip(poles, weights)), F(0))


class GeneralMatrix(CommonMatrix):
    def __init__(self, base, size):
        if base < 2 or size < 1:
            raise ValueError('base >= 2 and size >= 1 are required')
        self.base, self.size = base, size
        self.degree = 2*size-2
        self.kernel = short_kernel(base)
        self.lam = [sum((-i)**k for i in range(size)) for k in range(self.degree+1)]
        self.classes = [(F(-s, base), boundary_constant(base, s)) for s in range(1, base)
                        if gcd(s, base) == 1]
        self.parts = []
        for alpha, mass in self.kernel.items():
            sites = [alpha-j for j in range(self.degree+1)]
            for j, x in enumerate(sites):
                others = [y for y in sites if y != x]
                w = sum(prod(-i-y for y in others) for i in range(size)) / F(prod(x-y for y in others))
                if w:
                    self.parts.append((alpha, j, x, mass*w))
        self.poles = [x for _, _, x, _ in self.parts]
        self.weights = [w for _, _, _, w in self.parts]
        for alpha, mass in self.kernel.items():
            for k in range(self.degree+1):
                assert sum(w*x**k for a, _, x, w in self.parts if a == alpha) == mass*self.lam[k]
        points, values = [], []
        for z, gamma in self.classes:
            target = [-v-gamma*mass for v, mass in zip(self.primitives(z), self.lam)]
            dual = []
            for k, value in enumerate(target):
                known = sum(dual[i]*monomial_difference(i, k, z) for i in range(k))
                dual.append((value-known)/factorial(k))
            block = [F(0)]*(self.degree+1)
            for k in range(self.degree, -1, -1):
                order = self.degree-k
                known = sum((-1)**i*comb(order, i)*block[k+i] for i in range(1, order+1))
                block[k] = (-1)**k *dual[k]-known
            points.extend(z-k for k in range(self.degree+1))
            values.extend(block)
        self.B = interpolate(points, values)
        assert all(evaluate(self.B, x) == y for x, y in zip(points, values))
        for z, gamma in self.classes:
            assert all(a+b+gamma*c == 0 for a, b, c in zip(self.primitives(z), self.boundary_terms(z), self.lam))

    def primitives(self, point):
        point = F(point)
        shifts = [sum((1/(point+i-alpha) for i in range(1, j+1)), F(0))
                  for alpha, j, _, _ in self.parts]
        sums = power_sums(point, self.degree)
        return [sum(w*x**k*v for x, w, v in zip(self.poles, self.weights, shifts))
                +(self.base-1)*sum(self.lam[k-1-i]*sums[i] for i in range(k))
                for k in range(self.degree+1)]

    def moments(self, center):
        harmonic = sum(simple_fractions(n, self.kernel.keys(), self.kernel.values())
                       for n in range(1, center+1))
        return [-a-b-lam*harmonic for a, b, lam in zip(self.primitives(center),
                                                       self.boundary_terms(center), self.lam)]

    def normalized_determinant(self, center):
        moment = self.moments(center)
        rows = [[moment[i+j] for j in range(self.size)] for i in range(self.size)]
        return determinant(rows)/prod(factorial(j)**2 for j in range(self.size))

    def weights_modulo(self, first, last, p):
        order = self.degree+1
        coeff = [residue(c, p) for c in self.B]
        poly = {i:evaluate(coeff, i, p) for i in range(first-order, last+1)}
        local = [(residue(x, p), residue(w, p)) for x, w in zip(self.poles, self.weights)]
        for n in range(first, last+1):
            weight = sum(w*pow((n-x) % p, -1, p) for x, w in local)
            yield n, (weight+difference([poly[n-i] for i in range(order+1)], order)) % p


def scalar_checks():
    count = 0
    for base in [*range(2, 26), 30, 36, 60]:
        weights = short_kernel(base)
        for p in primes_below(1250):
            if p <= base:
                continue
            h, s = divmod(p, base)
            inv = [0, 1]+[0]*(p-2)
            for i in range(2, p):
                inv[i] = -(p//i)*inv[p % i] % p
            value = sum(residue(w, p)*sum(inv[(n-residue(x, p)) % p] for n in range(1, h+1))
                        for x, w in weights.items())
            assert (value+base*quotient(base, p)-residue(boundary_constant(base, s), p)) % p == 0
            count += 1
    return count


def matrix_checks():
    checked = short = 0
    for base in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12):
        for size in (2, 3):
            matrix = GeneralMatrix(base, size)
            gram = [[matrix.lam[i+j] for j in range(size)] for i in range(size)]
            assert determinant(gram) == prod(factorial(i)**2 for i in range(size))
            center = 8*base*size
            moments = matrix.moments(center)
            for p in primes_below(base*(center+size+4)):
                h = p//base
                if p <= max(2*base*base*(size+2), (base//2)*(center+2*size+1)):
                    continue
                if abs(h-center) > size+2:
                    continue
                sums = [0]*(matrix.degree+1)
                for n, w in matrix.weights_modulo(min(center,h)+1, max(center,h), p):
                    for j in range(len(sums)):
                        sums[j] = (sums[j]+w*pow(n,j,p)) % p
                sign = 1 if h >= center else -1
                actual = [residue(v-base*quotient(base,p)*mass,p) for v,mass in zip(moments,matrix.lam)]
                assert actual == [sign*total % p for total in sums], (base,size,center,p)
                checked += 1
                short += abs(h-center) < size
    return checked, short


if __name__ == '__main__':
    print('Short interval congruences:', scalar_checks(), flush=True)
    print('Common matrix congruences (total, short intervals):', matrix_checks(), flush=True)
