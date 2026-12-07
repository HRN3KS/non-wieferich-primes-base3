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
        # Pointwise weight bound in the last section, including the endpoint rounding.
        weight = N-abs(hp-L)
        check(weight <= min(Fraction(p,6),N) + 3, 'weight', q,p)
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


def main():
    anchors = [q for q in primerange(2,252) if (q//6+3)//4 >= 4]
    checks = [check_record(q) for q in anchors]
    offsets = sorted({offset for offset,_ in checks})
    check(offsets == [0,1,2,3], 'offset coverage')
    area = 24-6 + Fraction(24*(12-6),6) - Fraction(12**2-6**2,12)
    check(area == 33 and (21-Fraction(41,2))/area == Fraction(1,66), 'density arithmetic')
    print(f'Anchors from {anchors[0]} to {anchors[-1]}: {len(anchors)}')
    print(f'Prime/anchor sample checks: {sum(total for _,total in checks)}')
    print(f'Moving endpoint offsets: {offsets}')
    print('All integer measurements and input residues recovered.')
    print('Weighted area: 33. Counting margin: 1/2. Lower-bound arithmetic: 1/66.')


if __name__ == '__main__':
    main()
