#!/usr/bin/env python3
"""Exact-arithmetic finite checks for the revised base-three manuscript.

Run: python3 verify_base3.py --max-m 20
Checks remain active under python -O. Fixed rational inputs test integrality
and the full correction term. A separate CRT input for each m forces the
congruence at every tested prime coprime to 910. The CRT input varies with m
only for finite testing; in the theorem c must be fixed. These checks do
not prove the asymptotic result.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from math import prod


def check(condition, *context):
    if not condition:
        raise ArithmeticError(context)


def primerange(lo, hi):
    sieve = bytearray(b'\x01') * hi
    if hi > 0:
        sieve[0] = 0
    if hi > 1:
        sieve[1] = 0
    for k in range(2, int(hi**0.5) + 1):
        if sieve[k]:
            sieve[k*k:hi:k] = bytes(len(range(k*k, hi, k)))
    return [k for k in range(max(2, lo), hi) if sieve[k]]


def split(j):
    r = (j + 1) % 3 - 1
    return (j-r)//3, r


@lru_cache(None)
def D(j, s):
    u, r = split(j)
    if u >= 0:
        return sum((F(6, 6*i + 2*r - 1)**s for i in range(1,u+1)), F(0))
    return -sum((F(6, 6*i + 2*r - 1)**s for i in range(u+1,1)), F(0))


@lru_cache(None)
def R(j, s, v):
    u, r = split(j)
    return sum((F(3, 3*i+r)**s for i in range(1,v+u+1)), F(0))


@lru_cache(None)
def T0(j, v):
    return D(j,1)+D(-j,1)-R(j,1,v)-R(-j,1,v)


@lru_cache(None)
def U(j, v):
    return D(j,2)-D(-j,2)-R(j,2,v)+R(-j,2,v)


def coefficient(a,b):
    return 3*(F(1,b-a)-F(1,b+a))


def beta(a,b,v,gamma):
    if a == b:
        return U(a,v)
    return coefficient(a,b)*(T0(a,v)-T0(b,v)+gamma*((a%3!=0)-(b%3!=0)))


def E(a,n):
    return F(-6*a, 9*n*n-a*a)


def O(b,n):
    return F(18*n, 9*n*n-b*b)


def mod(x,p):
    x = F(x)
    check(x.denominator % p != 0, 'nonintegral reduction',x,p)
    return x.numerator*pow(x.denominator,-1,p)%p


def fermat(p):
    return ((pow(3,p-1,p*p)-1)//p)%p


def exponent(j,side,p,m):
    if p <= 3*m:
        w,t=0,p
        while t <= 9*m+6:
            w,t=w+1,t*p
        return w
    if j%3 == 0:
        collision = (side==0 and p%3==2) or (side==1 and p%3==1)
        return int(p <= (3*m+j if collision else 2*j))
    if p%3 == j%3:
        return int(p <= 6*m+j)
    return int(p <= 6*m-j or 2*p <= 6*m+j)


def crt_value(primes, denominator=910):
    n,M=0,1
    for p in primes:
        if denominator%p:
            n += M*((denominator*fermat(p)-n)*pow(M,-1,p)%p)
            M *= p
    return F(n,denominator)


def rank_mod(matrix,p):
    a=[row[:] for row in matrix]
    nr,nc=len(a),len(a[0])
    rank=0
    for j in range(nc):
        i=next((i for i in range(rank,nr) if a[i][j]%p),None)
        if i is None:
            continue
        a[rank],a[i]=a[i],a[rank]
        inv=pow(a[rank][j]%p,-1,p)
        a[rank]=[(v*inv)%p for v in a[rank]]
        for i in range(rank+1,nr):
            k=a[i][j]%p
            if k:
                a[i]=[(x-k*y)%p for x,y in zip(a[i],a[rank])]
        rank+=1
        if rank==nr:
            break
    return rank


def test(m):
    A=[j for j in range(1,3*m+1) if j%3 in (0,1)]
    B=[j for j in range(1,3*m+1) if j%3 in (0,2)]
    L=2*m
    ps=primerange(2,9*m+7)
    test_ps=primerange(6*m+1,24*m+2)
    d={a:prod(p**exponent(a,0,p,m) for p in ps) for a in A}
    e={b:prod(p**exponent(b,1,p,m) for p in ps) for b in B}
    c_crt=crt_value(test_ps)
    counts=dict(integer=0,congruence=0,rank=0,anchor=0,local_poles=0)
    if m==2:
        check(beta(4,3,4,F(3))==F(34901,6370),'collision example')
    if m==3:
        check(E(1,6)==F(-6,323) and mod(19*E(1,6),19)==3,'nodal pole example')
    nodal={}
    for p in test_ps:
        h=p//6
        nodes=range(min(h,L)+1,max(h,L)+1)
        sign=1 if h>=L else -1
        ea=[[mod(d[a]*E(a,n),p) for n in nodes] for a in A]
        ob=[[mod(e[b]*O(b,n),p) for n in nodes] for b in B]
        nodal[p]=[[sign*sum(x*y for x,y in zip(ra,rb))%p for rb in ob] for ra in ea]
        if any((3*n+j)%p==0 or (3*n-j)%p==0 for n in nodes for j in set(A+B)):
            counts['local_poles']+=1
        H=mod(R(0,1,h),p)
        for j in set(A+B):
            check(mod(T0(j,h)+3*(j%3!=0),p)==(-2*H-9*pow(2,-1,p)*fermat(p)*(j%3!=0))%p,'boundary',m,p,j)
            if j%3==0:
                check(mod(U(j,h),p)==0,'second order',m,p,j)
    for index,c in enumerate((F(0),F(-2,3),F(1,2),F(-7,15),c_crt)):
        gamma=3+F(9,2)*c
        g=gamma.denominator
        M=[]
        for a in A:
            row=[]
            for b in B:
                v=g*g*d[a]*e[b]*beta(a,b,L,gamma)
                check(v.denominator==1,'integer',m,c,a,b,v)
                row.append(v.numerator)
                counts['integer']+=1
            M.append(row)
        for p in test_ps:
            if c.denominator%p==0 or g%p==0:
                continue
            qp=fermat(p)
            difference=(mod(c,p)-qp)%p
            h=p//6
            residues=[[v%p for v in row] for row in M]
            for i,a in enumerate(A):
                for j,b in enumerate(B):
                    correction=0 if a==b else mod(coefficient(a,b),p)*9*pow(2,-1,p)*difference*((a%3!=0)-(b%3!=0))
                    target=(g*g*nodal[p][i][j]+g*g*d[a]*e[b]*correction)%p
                    check(residues[i][j]==target,'scaled congruence',m,c,p,a,b)
                    counts['congruence']+=1
            if index==4 and 910%p:
                check(difference==0,'CRT target',m,p)
            if difference==0:
                rank=rank_mod(residues,p)
                check(rank<=abs(h-L),'rank bound',m,c,p,rank)
                counts['rank']+=1
                if p==24*m+1:
                    check(rank==2*m,'anchor rank',m,c,p,rank)
                    counts['anchor']+=1
    for f in (D,R,T0,U):
        f.cache_clear()
    return counts


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--max-m',type=int,default=20)
    args=parser.parse_args()
    if args.max_m<2:
        parser.error('--max-m must be at least 2 (the manuscript assumes m>=2)')
    totals=dict(integer=0,congruence=0,rank=0,anchor=0,local_poles=0)
    for m in range(2,args.max_m+1):
        counts=test(m)
        for k,v in counts.items():
            totals[k]+=v
        print(f'm={m}: OK {counts}',flush=True)
    print('Totals:',totals)
    print('All finite checks passed; this is not a proof of the theorem.')


if __name__=='__main__':
    main()
