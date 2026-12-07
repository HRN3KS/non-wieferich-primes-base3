"""Exact finite checks for the sample-counting proof (Python 3.8+)."""
from fractions import Fraction
from math import prod
from verify_base3 import E, O, check, crt_value, mod, primerange
from verify_short import entry, factor


def interpolate(nodes, pole_indices, values, q):
    """Fit sum_j u_j/(X-t_j) using polynomial interpolation at X=n^2."""
    points = [n*n % q for n in nodes]
    poles = [mod(Fraction(j*j, 9), q) for j in pole_indices]
    numerators = [
        v * prod(s-t for t in poles) * pow(prod(s-r for r in points if r != s), -1, q) % q
        for s, v in zip(points, values)
    ]
    result = []
    for t in poles:
        numerator = sum(a * prod(t-r for r in points if r != s)
                        for a, s in zip(numerators, points))
        result.append(numerator * pow(prod(t-u for u in poles if u != t), -1, q) % q)
    return result


def check_record(q):
    h = q//6
    m = (h+3)//4
    L = h-2*m
    N = 2*m
    A = [j for j in range(1, 3*m+1) if j%3 != 2]
    B = [j for j in range(1, 3*m+1) if j%3 != 1]
    primes = primerange(6*m+1, q)
    P = prod(primes)
    # Vary the target only in this finite test, so every test prime exercises the identity.
    gamma = 3 + Fraction(9, 2)*crt_value(primes+[q], denominator=1)
    d = [gamma.denominator*factor(a, B, L) for a in A]
    e = [gamma.denominator*factor(b, A, L) for b in B]
    x = [(-1)**i * (P*(i+1) + i*i + 3) for i in range(N)]
    Y = []
    for a, da in zip(A, d):
        y = da * sum(xb*eb*entry(a,b,L,gamma) for xb,eb,b in zip(x,e,B))
        check(y.denominator == 1, 'integer', q, a)
        Y.append(y.numerator)
    quotients = [y//P for y in Y]

    residues = [0]*N
    modulus = 1
    for p in primes:
        hp = p//6
        nodes = list(range(min(L,hp)+1, max(L,hp)+1))
        samples = [sum(xb*mod(eb*O(b,n),p) for xb,eb,b in zip(x,e,B))%p for n in nodes]
        for i, (a,da) in enumerate(zip(A,d)):
            value = sum(mod(da*E(a,n),p)*v for n,v in zip(nodes,samples))
            if hp < L:
                value = -value
            residues[i] += modulus*((value-residues[i])*pow(modulus,-1,p)%p)
        modulus *= p
        weight = N-abs(hp-L)
        limiting_weight = 2*m-abs(Fraction(p,6)-2*m)
        check(weight <= N and abs(weight-limiting_weight) <= 4, 'weight', q, p)
    check([P*k+r for k,r in zip(quotients,residues)] == Y, 'quotients and samples', q)

    nodes = list(range(L+1,h+1))
    sample_values = []
    for selected in nodes:
        # Choose a combination of even fractions that picks out just one node.
        u = interpolate(nodes,A,[int(n==selected) for n in nodes],q)
        even_coeffs = [v*pow(mod(-Fraction(2*a,3)*da,q),-1,q)%q
                       for a,da,v in zip(A,d,u)]
        sample_values.append(sum(c*y for c,y in zip(even_coeffs,Y))%q)
    odd_values = [v*pow(2*n,-1,q)%q for n,v in zip(nodes,sample_values)]
    u = interpolate(nodes,B,odd_values,q)
    check([v*pow(eb,-1,q)%q for v,eb in zip(u,e)] == [xb%q for xb in x],
          'input from measurements at q', q)
    return 2*m-L, len(primes)


def check_denominators(max_m):
    """Test the assignment of each prime power to the four ordinary lcm bounds."""
    checks = 0
    for m in range(4, max_m+1):
        A = [j for j in range(1, 3*m+1) if j % 3 != 2]
        B = [j for j in range(1, 3*m+1) if j % 3 != 1]
        powers = []
        for p in primerange(2, 9*m+1):
            if p == 3:
                continue
            v = p
            while v <= 9*m:
                powers.append(v)
                v *= p
        for L in range(2*m-3, 2*m+1):
            for i in range(1, m+1):
                integer_A = factor(3*i, B, L)
                integer_B = factor(3*i, A, L)
                fractional_A = factor(3*i-2, B, L)
                fractional_B = factor(3*i-1, A, L)
                caps = (3*m+3*i, max(6*i, 2*m+i), 6*m+3*i,
                        max(6*m-3*i+2, 3*m+3*i//2))
                for v in powers:
                    if v % 3 == 1:
                        scales = (integer_B, integer_A, fractional_A, fractional_B)
                    else:
                        scales = (integer_A, integer_B, fractional_B, fractional_A)
                    for scale, cap in zip(scales, caps):
                        check(scale % v != 0 or v <= cap, 'prime-power cap', m, L, i, v, cap)
                    checks += 1
    return checks


def main():
    anchors = [q for q in primerange(2,252) if (q//6+3)//4 >= 4]
    checks = [check_record(q) for q in anchors]
    offsets = sorted({offset for offset,_ in checks})
    check(offsets == [0,1,2,3], 'offset coverage')
    max_m = 48
    groups = check_denominators(max_m)
    cost = Fraction(39,2) + Fraction(2,5) + Fraction(1,4)
    total_weight = (12-6)*Fraction(1+2,2) + (24-12)*Fraction(2+0,2)
    margin = total_weight-cost
    check(cost == Fraction(403,20) and margin == Fraction(17,20), 'counting margin')
    check(margin/(2*(24-6)) == Fraction(17,720), 'density bound')
    print(f'Anchors from {anchors[0]} to {anchors[-1]}: {len(anchors)}')
    print(f'Prime/anchor sample checks: {sum(total for _,total in checks)}')
    print(f'Moving endpoint offsets: {offsets}')
    print('All integer measurements and input residues recovered.')
    print(f'Four-factor prime-power checks: {groups}, m = 4..{max_m}, all four endpoints.')
    print('Total weight: 21. Denominator bound: 403/20. Margin: 17/20. Density bound: 17/720.')


if __name__ == '__main__':
    main()
