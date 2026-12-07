"""Exact checks of the base-five scalar congruence and its 5-adic valuation."""

from fractions import Fraction
from math import factorial, isqrt, log


def primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            for i in range(p * p, bound + 1, p):
                sieve[i] = 0
    return [i for i, flag in enumerate(sieve) if flag]


def endpoint(p):
    return p // 5 if p % 5 in (1, 4) else 2 * p // 5


def fermat_value(p):
    return 5 * ((pow(5, p - 1, p * p) - 1) // p) % p


def scalar_values(bound):
    a = b = Fraction(1)
    y = Fraction(2, 3)
    for k in range(1, bound + 1):
        numerator = (5 * k - 4) * (5 * k - 1)
        a *= Fraction(numerator, 25 * k * k)
        b *= Fraction(4 * numerator, 25 * (2 * k - 1) * (2 * k + 1))
        y += (3 * a + b) / (2 * k)
        yield k, y


def scalar_mod(n, p):
    a = b = 1
    y = 2 * pow(3, -1, p) % p
    for k in range(1, n + 1):
        numerator = (5 * k - 4) * (5 * k - 1)
        a = a * numerator * pow(25 * k * k, -1, p) % p
        b = b * 4 * numerator * pow(25 * (2 * k - 1) * (2 * k + 1), -1, p) % p
        y = (y + (3 * a + b) * pow(2 * k, -1, p)) % p
    return y


def independent_harmonic_check(p):
    h = endpoint(p)
    assert (25 * h * (h + 1) + 4) % p == 0
    total = 0
    for j in range(1, h + 1):
        total += 3 * pow(j, -1, p) + 4 * j * pow(4 * j * j - 1, -1, p)
    assert (2 * pow(3, -1, p) - total) % p == fermat_value(p)


def valuation_5(integer):
    v = 0
    while integer % 5 == 0:
        integer //= 5
        v += 1
    return v


def run():
    small_primes = [p for p in primes(5 * 151) if p > 5]
    counts = {s: 0 for s in (1, 2, 3, 4)}
    powers = {5**r: r for r in range(1, 5)}
    for n, y in scalar_values(max(powers)):
        assert y > Fraction(2, 3)
        if n <= 150:
            for p in small_primes:
                if 2 * n + 1 < p and endpoint(p) <= n:
                    actual = y.numerator * pow(y.denominator, -1, p) % p
                    assert actual == fermat_value(p), (n, p)
                    counts[p % 5] += 1
        if n in powers:
            expected = -2 * n - 2 * valuation_5(factorial(n)) - powers[n]
            assert valuation_5(y.numerator) - valuation_5(y.denominator) == expected
            print(f"n={n:3} v5(Y_n)={expected:5} log(num)/n={log(y.numerator)/n:.6f}")
    for p in (20771, 40487):
        assert all(p % q for q in primes(isqrt(p)))
        assert fermat_value(p) == 0
        assert scalar_mod(endpoint(p), p) == 0
        assert scalar_mod((p - 3) // 2, p) == 0
        independent_harmonic_check(p)
    for p in primes(2000):
        if p > 5:
            independent_harmonic_check(p)
    print(f"Exact rational congruence checks by p mod 5: {counts} (total {sum(counts.values())})")
    print("Independent interval sums checked for primes 5 < p <= 2000 and p=20771,40487.")
    print("Both Wieferich cases also checked at both endpoints of the allowed n interval.")


if __name__ == "__main__":
    run()
