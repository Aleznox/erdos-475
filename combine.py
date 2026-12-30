# Combine hito5 shards: sum coef_mod per prime over 156 shards/pattern,
# CRT to exact signed coefficient (bound |coef| < 2^270.1 for k=14,
# product of 9 primes > 2^278.9), then gcd of the two patterns.
import glob, math, re, sys
PRIMES=[2147483647,2147483629,2147483587,2147483579,2147483563,
        2147483549,2147483543,2147483497,2147483489]
def crt(residues, primes):
    x=0; M=1
    for r,p in zip(residues,primes):
        t=((r-x)%p)*pow(M,-1,p)%p
        x+=M*t; M*=p
    if x>M//2: x-=M
    return x,M
coefs={}
for z in (13,12):
    files=sorted(glob.glob(f"shards/z{z}-*.txt"))
    assert len(files)==156, (z,len(files))
    sums=[0]*9; leaves=0
    for f in files:
        txt=open(f).read()
        leaves+=int(re.search(r"leaves=(\d+)",txt).group(1))
        rows=re.findall(r"prime=(\d+) S_mod=(\d+) coef_mod=(\d+)",txt)
        assert len(rows)==9 and [int(r[0]) for r in rows]==PRIMES, f
        for j,r in enumerate(rows): sums[j]=(sums[j]+int(r[2]))%PRIMES[j]
    assert leaves==math.factorial(13), leaves
    coef,M=crt(sums,PRIMES)
    # L1 bound check
    bound=2**91
    for s in range(1,14):
        for e in range(s+1,14): bound*=e-s+1
    assert abs(coef)<=bound and 2*bound<M
    for j,p in enumerate(PRIMES): assert coef%p==sums[j]
    coefs[z]=coef
    print(f"z={z} leaves={leaves} coef={coef}")
    print(f"z={z} |coef| bits={abs(coef).bit_length()} bound bits={bound.bit_length()}")
g=math.gcd(coefs[13],coefs[12])
print("gcd =",g)
# factor gcd by trial division up to 10^6, report residual
n=g; fac={}
d=2
while d*d<=n and d<=10**6:
    while n%d==0: fac[d]=fac.get(d,0)+1; n//=d
    d+=1 if d==2 else 2
print("gcd factors (trial<=1e6):",fac,"residual:",n)
