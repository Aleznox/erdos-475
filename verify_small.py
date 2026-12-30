# Independent exact check: polynomial DP coefficient (small k, all z)
# vs coef.c modulo all nine primes. Run from package dir after compiling coef.
import subprocess
from collections import defaultdict
def coef_dp(k,z):
    cap=tuple(0 if i==z else k-1 for i in range(k))
    dp={tuple([0]*k):1}; factors=[]
    for i in range(k):
        for j in range(i+1,k): factors.append([(j,1),(i,-1)])
    for s in range(1,k):
        for e in range(s+1,k): factors.append([(t,1) for t in range(s,e+1)])
    assert len(factors)==(k-1)**2
    for f in factors:
        nd=defaultdict(int)
        for exp,coef in dp.items():
            for var,c in f:
                if exp[var]<cap[var]:
                    ne=list(exp); ne[var]+=1; nd[tuple(ne)]+=coef*c
        dp={e:c for e,c in nd.items() if c}
    return dp.get(cap,0)
for k in range(3,10):
    for z in range(k):
        exact=coef_dp(k,z)
        out=subprocess.check_output(["./coef",str(k),str(z)]).decode()
        for line in out.splitlines()[1:]:
            prime=int(line.split("prime=")[1].split()[0])
            coef=int(line.split("coef_mod=")[1].split()[0])
            assert coef==exact%prime,(k,z,exact,prime,coef)
    print(f"k={k} all z OK")
print("PASS")
