"""Check the denominators of the harmonic sums using exact fractions and p^2 arithmetic."""

from fractions import Fraction as F
from math import gcd, log
from pathlib import Path
import sys

from verify_positive_scalar import endpoint, fermat_value, primes, valuation_5

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "general"))
from verify_general_matrix import boundary_constant


def base_five_sums(limit):
    first_harmonic = second_harmonic = total = F(0)
    normalizer = F(1)
    for j in range(1, limit + 1):
        first_harmonic += F(1, j)
        second_harmonic += F(1, 2 * j - 1) + F(1, 2 * j)
        residue = 2 * (first_harmonic + second_harmonic) + F(1, 2 * j + 1) - F(5, 3)
        weight = F(5, (5 * j + 1) * (5 * j + 4))
        total += weight * residue
        normalizer += weight
        yield j, total, normalizer


def small_prime_checks():
    count = in_support = 0
    prime_list = primes(1100)
    values = {p: fermat_value(p) for p in prime_list if p > 5}
    for n, total, normalizer in base_five_sums(3000):
        if n in (125, 625, 1500, 3000):
            print(f"n={n:4} log(den A_n)/n={log(total.denominator)/n:.6f}")
        if n > 200:
            continue
        scale = 1
        while scale * 5 <= 2 * n + 1:
            scale *= 5
        z = total / normalizer
        assert valuation_5(total.denominator) <= max(0, valuation_5(scale) - 1)
        assert valuation_5(z.denominator) <= max(0, valuation_5(scale) - 1)
        for p, target in values.items():
            if p <= 2 * n + 1:
                continue
            included = endpoint(p) <= n
            pole = included and target != 0
            assert (total.denominator % p == 0) == pole, (n, p)
            assert total.denominator % (p * p) != 0
            if included:
                assert (z.numerator * pow(z.denominator, -1, p) + target) % p == 0
                in_support += 1
            count += 1
    return count, in_support


def known_zero(p):
    """Reduce each summand locally, including the value at the unique singular weight."""
    assert fermat_value(p) == 0
    square = p * p
    harmonic = total_mod_p = 0
    singular = []
    for j in range(1, endpoint(p) + 1):
        harmonic = (harmonic + 3 * pow(j, -1, square)
                    + 4 * j * pow(4 * j * j - 1, -1, square)) % square
        value = (harmonic - 2 * pow(3, -1, square)) % square
        divisor = (5 * j + 1) * (5 * j + 4)
        if divisor % p:
            term = value * pow(divisor, -1, p)
        else:
            assert divisor % square and value % p == 0
            term = (value // p) * pow(divisor // p, -1, p)
            singular.append(j)
        total_mod_p = (total_mod_p + 5 * term) % p
    assert singular == [endpoint(p)]
    print(f"p={p}: A_h is p-integral and A_h mod p = {total_mod_p}")


def classwise_checks():
    count = 0
    for a in [*range(2, 17), 20, 25]:
        b = a // 2
        classes = [s for s in range(1, a) if gcd(s, a) == 1]
        corrections = {s: boundary_constant(a, s) for s in classes}
        sums = dict.fromkeys(classes, F(0))
        cases = [(p, p % a, p // a, pow(a, p - 1, p * p) != 1)
                 for p in primes(55 * a) if p > a * a]
        harmonic = F(0)
        for n in range(1, 51):
            for k in range(1, b + 1):
                c = 1 if 2 * k == a else 2
                harmonic += sum(F(c, k * n - j) for j in range(k))
            for s in classes:
                sums[s] += (harmonic - corrections[s]) / (a * n + s)
            for p, s, h, nonzero in cases:
                if p > max(b * (n + 1), n + 1):
                    denominator = sums[s].denominator
                    assert (denominator % p == 0) == (h <= n and nonzero), (a, s, n, p)
                    assert denominator % (p * p) != 0
                    count += 1
    return count


if __name__ == "__main__":
    pairs, support = small_prime_checks()
    print(f"Base five: {pairs} denominator checks, including {support} eligible endpoint pairs.")
    for prime in (20771, 40487):
        known_zero(prime)
    print(f"Classwise denominator checks across integer bases: {classwise_checks()}.")
