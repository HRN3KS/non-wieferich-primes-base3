#!/usr/bin/env python3
"""Exact-arithmetic consistency checks for the companion base-three draft.

Checks integrality of all scaled rational moments, the endpoint residual
for every relevant prime, and the scaled oriented-sum congruence including
its full Fermat-quotient correction. Uses only the Python standard library.
Run: python verify_base3.py --max-m 20
Finite checks cannot certify the asymptotic argument or the theorem.
"""
from fractions import Fraction as F
from argparse import ArgumentParser

def primerange(lo, hi):
    """Small prime sieve; half-open interval."""
    sieve = bytearray(b"\x01") * hi
    if hi > 0: sieve[0] = 0
    if hi > 1: sieve[1] = 0
    for k in range(2, int(hi**0.5) + 1):
        if sieve[k]:
            for j in range(k*k, hi, k): sieve[j] = 0
    return (k for k in range(max(2, lo), hi) if sieve[k])
from math import prod
from functools import lru_cache

def split(a):
    r=(a+1)%3-1
    return (a-r)//3,r

def signed_sum(u,fn):
    return sum((fn(i) for i in range(1,u+1)),F(0)) if u>=0 else -sum((fn(i) for i in range(u+1,1)),F(0))
@lru_cache(None)
def D(a,s):
    u,r=split(a)
    return signed_sum(u,lambda i:F(6,6*i+2*r-1)**s)
@lru_cache(None)
def R(a,s,L):
    u,r=split(a)
    return sum((F(3,3*i+r)**s for i in range(1,L+u+1)),F(0))
@lru_cache(None)
def T(a,L): return D(a,1)+D(-a,1)-R(a,1,L)-R(-a,1,L)+3*(a%3!=0)
@lru_cache(None)
def U(a,L): return D(a,2)-D(-a,2)-R(a,2,L)+R(-a,2,L)
def beta(a,b,L): return U(a,L) if a==b else 3*(F(1,b-a)-F(1,b+a))*(T(a,L)-T(b,L))
def E(a,n): return F(3,3*n+a)-F(3,3*n-a)
def O(a,n): return F(3,3*n+a)+F(3,3*n-a)
def mod(x,p): return x.numerator*pow(x.denominator,-1,p)%p

def exponent(j,side,p,m):
    if p<=3*m:
        c=0;t=p
        while t<=9*m+6: c+=1;t*=p
        return c
    if j%3==0:
        collision=(side==0 and p%3==2) or (side==1 and p%3==1)
        return int(p<= (3*m+j if collision else 2*j))
    if p%3==j%3: return int(p<=6*m+j)
    return int(p<=6*m-j or 2*p<=6*m+j)

def test(m):
    A=[j for j in range(1,3*m+1) if j%3 in (0,1)]
    B=[j for j in range(1,3*m+1) if j%3 in (0,2)]
    L=2*m
    ps=list(primerange(2,9*m+7))
    d={a:prod(p**exponent(a,0,p,m) for p in ps) for a in A}
    e={b:prod(p**exponent(b,1,p,m) for p in ps) for b in B}
    vals={(a,b):beta(a,b,L) for a in A for b in B}
    for (a,b),val in vals.items():
        assert (d[a]*e[b]*val).denominator==1,('integer',m,a,b,val)
    for p in primerange(6*m+1,24*m+3):
        h=p//6; q=(pow(3,p-1,p*p)-1)//p%p
        for a in set(A+B):
            assert mod(T(a,h),p)==(-2*mod(R(0,1,h),p)-9*pow(2,-1,p)*q*(a%3!=0))%p,('T',m,p,a)
            if a%3==0: assert mod(U(a,h),p)==0
        lo,hi=sorted((h,L));sgn=1 if h>=L else -1
        ea={(a,n):mod(d[a]*E(a,n),p) for a in A for n in range(lo+1,hi+1)}
        ob={(b,n):mod(e[b]*O(b,n),p) for b in B for n in range(lo+1,hi+1)}
        for (a,b),val in vals.items():
            correction=0 if a==b else mod(3*(F(1,b-a)-F(1,b+a)),p)*(-9*pow(2,-1,p)*q*((a%3!=0)-(b%3!=0)))%p
            left=mod(d[a]*e[b]*val,p)
            right=(sgn*sum(ea[a,n]*ob[b,n] for n in range(lo+1,hi+1))+d[a]*e[b]*correction)%p
            assert left==right,('reduction',m,p,a,b,left,right)
    D.cache_clear();R.cache_clear();T.cache_clear();U.cache_clear()
if __name__ == "__main__":
    parser = ArgumentParser(description="Check the base-3 rational moments and local scalings by exact arithmetic (c=0).")
    parser.add_argument("--max-m", type=int, default=20)
    args = parser.parse_args()
    for m in range(1, args.max_m + 1):
        test(m)
        print(f"m={m}: OK", flush=True)
    print("All finite checks passed. This is not a proof of the general theorem.")
