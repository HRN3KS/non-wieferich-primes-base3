"""Exact tests of the symmetric positive scalar at arbitrary integer bases."""

from fractions import Fraction as F
from math import gcd

from verify_general_matrix import short_kernel
from verify_base5_common_matrix import primes_below, residue
from verify_positive_scalar import scalar_values as base_five_values


def scalar_values(base, bound):
    weights = short_kernel(base)
    ratios = dict.fromkeys(weights, F(1))
    total = F(0)
    for k in range(1, base // 2 + 1):
        count = 1 if 2 * k == base else 2
        for j in range(1, k):
            total += F(count, 2) * (F(base, base * j - k) - F(1, j))
    for m in range(1, bound + 1):
        top = F((base * (m - 1) + 1) * (base * m - 1), base * base)
        for pole in weights:
            ratios[pole] *= top / (m * m - pole * pole)
        total += sum(weights[pole] * ratios[pole] for pole in weights) / (2 * m)
        yield m, total


def class_distance(s, base):
    inverse = pow(s, -1, base)
    return min(inverse, base - inverse)


def density_constant(base):
    ds = [class_distance(s, base) for s in range(1, base) if gcd(s, base) == 1]
    return sum(max(0, F(base, d) - base // 2) for d in ds) / len(ds)


def run():
    for base in range(2, 401):
        phi = sum(gcd(s, base) == 1 for s in range(1, base))
        expected = F(1 if base == 2 else 2) if base <= 3 else F(base + 2 * (base % 2), phi)
        assert density_constant(base) == expected

    bound = 80
    assert list(scalar_values(5, bound)) == list(base_five_values(bound))
    bases = [*range(2, 22), 24, 25, 30]
    total_checked = 0
    for base in bases:
        candidates = []
        for p in primes_below(base * (bound + 1)):
            if p <= base * base:
                continue
            inv = pow(base, -1, p)
            h = min(-inv % p, (inv - 1) % p)
            d = class_distance(p % base, base)
            assert h == d * p // base
            value = base * ((pow(base, p - 1, p * p) - 1) // p) % p
            candidates.append((p, h, value))
        checked = 0
        for n, y in scalar_values(base, bound):
            assert y > 0
            for p, h, expected in candidates:
                if p > (base // 2) * (n + 1) and h <= n:
                    assert residue(y, p) == expected, (base, n, p)
                    checked += 1
        assert checked > 0
        total_checked += checked
    print(f"Positive scalar: {total_checked} exact (a,n,p) checks over {len(bases)} bases.")
    print(f"All {bound} base-five rationals agree with the specialized recurrence.")
    print("Prime-weight coefficient verified by complete residue enumeration for 2 <= a <= 400.")


if __name__ == "__main__":
    run()
