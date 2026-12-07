"""Exact checks for the common rational matrix for base 5. Python 3.10+.

Run with: python verify_base5_common_matrix.py
The moment arrays use the monomial basis. The ratio det(M) / det(Lambda)
coincides with that in the note because the ratio is invariant under a
simultaneous basis change. No third-party modules are needed.
"""
from fractions import Fraction
from math import comb, factorial, isqrt, log, prod


def primes_below(limit):
    sieve = bytearray([1]) * limit
    sieve[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(sieve[p * p::p]))
    return [p for p, is_prime in enumerate(sieve) if is_prime]


def fermat_quotient(p):
    return (pow(5, p - 1, p * p) - 1) // p


def residue(value, p):
    value = Fraction(value)
    return value.numerator * pow(value.denominator, -1, p) % p


def evaluate(coefficients, point, modulus=None):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * point + coefficient
        if modulus is not None:
            value %= modulus
    return value


def difference(values, order, start=0):
    """Backward difference from the list [f(x), f(x-1), ...]."""
    return sum((-1)**i * comb(order, i) * values[start+i]
               for i in range(order+1))


def monomial_difference(order, degree, point):
    return sum((-1)**i * comb(order, i) * (point-i)**degree
               for i in range(order+1))


def interpolate(points, values):
    """Coefficients in increasing powers, by Newton divided differences."""
    divided = list(values)
    coefficients = [Fraction(0)] * len(points)
    basis = [Fraction(1)]
    for k, point in enumerate(points):
        if k:
            for j in range(len(points)-1, k-1, -1):
                divided[j] = (divided[j] - divided[j-1]) / (points[j] - points[j-k])
        for i, entry in enumerate(basis):
            coefficients[i] += divided[k] * entry
        basis = ([-point*basis[0]]
                 + [basis[i-1]-point*basis[i] for i in range(1, len(basis))]
                 + [basis[-1]])
    return coefficients


def determinant(rows):
    work = [list(map(Fraction, row)) for row in rows]
    result = Fraction(1)
    for j in range(len(work)):
        pivot_row = next((i for i in range(j, len(work)) if work[i][j]), None)
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != j:
            work[j], work[pivot_row] = work[pivot_row], work[j]
            result = -result
        pivot = work[j][j]
        result *= pivot
        for i in range(j+1, len(work)):
            factor = work[i][j] / pivot
            for k in range(j+1, len(work)):
                work[i][k] -= factor * work[j][k]
    return result


def power_sums(point, highest_degree):
    """Values of the polynomial continuation of sum_{1 <= n <= x} n^k."""
    sums = [point]
    for k in range(1, highest_degree+1):
        lower = sum(comb(k+1, i)*sums[i] for i in range(k))
        sums.append(((point+1)**(k+1) - 1 - lower) / (k+1))
    return sums


class CommonMatrix:
    endpoint_constants = (0, 0, 10, Fraction(10, 3))

    def __init__(self, size):
        self.size = size
        self.degree = 2*size - 2
        order = 2*size - 1
        self.poles = [Fraction(-j, 2) for j in range(order+1)]
        self.weights = [(2+(-1)**j)*comb(order, j) for j in range(order+1)]
        self.lam = [sum(comb(order, j)*self.poles[j]**k
                        for j in range(0, order+1, 2))
                    for k in range(self.degree+1)]
        points, values = [], []
        for s, constant in enumerate(self.endpoint_constants, 1):
            z = Fraction(-s, 5)
            targets = [-v-constant*mass for v, mass in zip(self.primitives(z), self.lam)]
            dual = []
            for k, target in enumerate(targets):
                known = sum(dual[i]*monomial_difference(i, k, z) for i in range(k))
                dual.append((target-known) / factorial(k))
            block = [Fraction(0)] * (self.degree+1)
            for k in range(self.degree, -1, -1):
                order_k = self.degree-k
                known = sum((-1)**i*comb(order_k, i)*block[k+i]
                            for i in range(1, order_k+1))
                block[k] = (-1)**k * dual[k] - known
            points.extend(z-k for k in range(self.degree+1))
            values.extend(block)
        self.B = interpolate(points, values)
        assert all(evaluate(self.B, x) == y for x, y in zip(points, values))
        for s, constant in enumerate(self.endpoint_constants, 1):
            z = Fraction(-s, 5)
            total = zip(self.primitives(z), self.boundary_terms(z), self.lam)
            assert all(a+b+constant*c == 0 for a, b, c in total)

    def primitives(self, point):
        """P_U(point) from Lemma 1, for U = 1, t, ..., t^d."""
        point = Fraction(point)
        shifts = []
        for j in range(len(self.weights)):
            if j % 2:
                shifts.append(sum((1/(point+k+Fraction(1, 2)) for k in range(j//2+1)), Fraction(0)))
            else:
                shifts.append(sum((1/(point+k) for k in range(1, j//2+1)), Fraction(0)))
        sums = power_sums(point, self.degree)
        result = []
        for degree in range(self.degree+1):
            polar = sum(w*x**degree*v for x, w, v in zip(self.poles, self.weights, shifts))
            polynomial = 4*sum(self.lam[degree-1-i]*sums[i] for i in range(degree))
            result.append(polar+polynomial)
        return result

    def boundary_terms(self, point, values=None):
        if values is None:
            values = [evaluate(self.B, point-i) for i in range(self.degree+1)]
        coeff = [(-1)**k*difference(values, self.degree-k, k)
                 for k in range(self.degree+1)]
        return [sum(coeff[k]*monomial_difference(k, j, point) for k in range(j+1))
                for j in range(self.degree+1)]

    def moments(self, center):
        harmonic = sum((Fraction(3, i)+Fraction(2, 2*i-1) for i in range(1, center+1)), Fraction(0))
        return [-a-b-c*harmonic for a, b, c in
                zip(self.primitives(center), self.boundary_terms(center), self.lam)]

    def normalized_determinant(self, center):
        moment = self.moments(center)
        rows = [[moment[i+j] for j in range(self.size)] for i in range(self.size)]
        gram = prod(comb(2*self.size-1, 2*j)*factorial(j)**2 for j in range(self.size))
        return determinant(rows) / gram

    def weights_modulo(self, first, last, p):
        order = self.degree+1
        coeff = [residue(value, p) for value in self.B]
        polynomial = {i:evaluate(coeff, i, p) for i in range(first-order, last+1)}
        for n in range(first, last+1):
            rational = sum(2*w*pow(2*n+j, -1, p) for j, w in enumerate(self.weights))
            correction = difference([polynomial[n-i] for i in range(order+1)], order)
            yield n, (rational+correction) % p


def check_scalar():
    primes = [p for p in primes_below(10001) if p > 5] + [20771, 40487]
    for p in primes:
        h = p//5
        inv = [0, 1] + [0]*(2*h)
        for i in range(2, len(inv)):
            inv[i] = -(p//i)*inv[p % i] % p
        value = sum(3*inv[n]+inv[2*n-1]+inv[2*n+1] for n in range(1, h+1))
        constant = 2*pow(3, -1, p) if p % 5 in (1, 4) else 4
        assert (value+5*fermat_quotient(p)-constant) % p == 0
    print(f'Scalar congruences verified at {len(primes)} primes.')


def check_matrices():
    checked = short = 0
    for size in (1, 2, 3, 4, 6):
        matrix = CommonMatrix(size)
        for center in (size, 6*size, 15*size):
            moments = matrix.moments(center)
            for p in primes_below(371)+[20771, 40487]:
                if p <= max(10*size+10, 2*center+2*size+6):
                    continue
                h = p//5
                sign = 1 if h >= center else -1
                sums = [0]*(matrix.degree+1)
                for n, weight in matrix.weights_modulo(min(h, center)+1, max(h, center), p):
                    power = 1
                    for j in range(len(sums)):
                        sums[j] = (sums[j]+power*weight) % p
                        power = power*n % p
                q = fermat_quotient(p)
                observed = [residue(value-5*q*mass, p) for value, mass in zip(moments, matrix.lam)]
                assert observed == [sign*value % p for value in sums], (size, center, p)
                checked += 1
                short += abs(h-center) < size
    print(f'Matrix congruences verified in {checked} cases, including {short} short intervals.')


def check_anchor(p, size):
    """Check the full-rank modification at an actual base-5 Wieferich prime."""
    assert fermat_quotient(p) == 0 and p > 30*size+20
    matrix = CommonMatrix(size)
    h = p//5
    center = h-size
    lag = matrix.degree+1
    weight = dict(matrix.weights_modulo(center+1, h, p))
    extra = {h-i:0 for i in range(lag)}
    for n in range(h, center, -1):
        known = sum((-1)**i*comb(lag, i)*extra[n-i] for i in range(lag))
        extra[n-lag] = (-1)**lag*(1-weight[n]-known) % p
    terms = matrix.boundary_terms(center, [extra[center-i] for i in range(lag)])
    corrected = [(residue(v, p)-a) % p for v, a in zip(matrix.moments(center), terms)]
    endpoint_gram = [sum(pow(n, j, p) for n in range(center+1, h+1)) % p
                     for j in range(matrix.degree+1)]
    assert corrected == endpoint_gram
    rows = [[corrected[i+j] for j in range(size)] for i in range(size)]
    assert residue(determinant(rows), p) != 0
    print(f'Anchor p={p}, size={size}: corrected matrix is invertible modulo p.')


def rational_interpolation_example(size=6):
    """Keep the same interpolation values, using the denominator Z(t+1/10)."""
    matrix = CommonMatrix(size)
    points = [Fraction(-s, 5)-i for s in range(1, 5) for i in range(matrix.degree+1)]
    shift = Fraction(1, 10)

    def denominator(point):
        return prod(point-x+shift for x in points)

    targets = [evaluate(matrix.B, x)*denominator(x) for x in points]
    numerator = interpolate(points, targets)
    center = 7*size
    boundary_values = [evaluate(numerator, center-i)/denominator(center-i)
                       for i in range(matrix.degree+1)]
    moments = matrix.moments(center)
    polynomial_terms = matrix.boundary_terms(center)
    rational_terms = matrix.boundary_terms(center, boundary_values)
    adjusted = [v+p-r for v, p, r in zip(moments, polynomial_terms, rational_terms)]
    rows = [[adjusted[i+j] for j in range(size)] for i in range(size)]
    gram = prod(comb(2*size-1, 2*j)*factorial(j)**2 for j in range(size))
    value = determinant(rows) / gram
    log_num = log(abs(value.numerator))/size**2
    log_abs = log_num-log(value.denominator)/size**2
    print(f'Rational interpolation, N={size}, L={center}: '
          f'normalized log numerator={log_num:.4f}, normalized log absolute value={log_abs:.4f}')


if __name__ == '__main__':
    check_scalar()
    check_matrices()
    for prime in (20771, 40487):
        check_anchor(prime, 4)
    for size in (2, 3, 4, 6):
        value = CommonMatrix(size).normalized_determinant(7*size)
        scaled = log(abs(value.numerator)) / size**2
        print(f'N={size}, L={7*size}, normalized log numerator={scaled:.4f}')
    rational_interpolation_example()
