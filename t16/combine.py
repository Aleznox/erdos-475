#!/usr/bin/env python3
"""CRT exacto t=16 desde dp16-prime1..7.log; 6 primos CRT, 7o control."""
import math, os, re
from fractions import Fraction
PRIMES=[18446744073709551557,18446744073709551533,18446744073709551521,
18446744073709551437,18446744073709551427,18446744073709551359,
18446744073709551337]
RADII={15:[1000,2.418,1.440,1.068,0.875,0.762,0.695,0.657,0.641,0.646,0.670,0.719,0.799,0.927,1.111,0.001],
14:[1000,2.809,1.666,1.231,1.006,0.874,0.794,0.748,0.727,0.728,0.751,0.797,0.871,0.961,0.001,2.137]}
def bound(z):
    r=[Fraction(str(x)) for x in RADII[z]]; k=16; B=Fraction(1)
    for i in range(k):
        for j in range(i+1,k): B*=r[i]+r[j]
    for a in range(1,k):
        t=Fraction(0)
        for e in range(a,k):
            t+=r[e]
            if e>a: B*=t
    for i in range(k):
        if i!=z: B/=r[i]**(k-1)
    return B
def crt(pairs):
    x,M=0,1
    for r,p in pairs:
        x+=M*(((r-x)*pow(M,-1,p))%p); M*=p; x%=M
    return (x-M if x>M//2 else x),M
base=os.path.dirname(os.path.abspath(__file__))
data={}
for i,p in enumerate(PRIMES,1):
    txt=open(os.path.join(base,f"dp16-prime{i}.log")).read()
    data[i]={k:int(v) for k,v in re.findall(r"(\w+)=(\d+)",txt)}
coefs={}
for key,z in (("coef_last_mod",15),("coef_second_mod",14)):
    val,M=crt([(data[i][key],PRIMES[i-1]) for i in range(1,7)])
    B=bound(z)
    print(key,val,"bits",abs(val).bit_length())
    print(f"  Cauchy <2^{math.log2(float(B)):.1f}, producto 6 primos >2^{M.bit_length()-1}")
    assert B<M//2 and abs(val)<B
    assert val%PRIMES[6]==data[7][key], "septimo primo no coincide"
    print("  septimo primo OK"); coefs[key]=val
g=math.gcd(coefs["coef_last_mod"],coefs["coef_second_mod"])
print("gcd =",g)
assert g==32
print("t=16 proved for every prime p >= 17 (16 nonzero elements force p>16)")
