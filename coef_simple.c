// Own implementation: Nullstellensatz coefficient for Graham #475, size k.
// P(x)=prod_{i<j}(x_j-x_i) * prod_{intervals [s,e], e-s>=1}(x_s+...+x_e), deg=(k-1)^2.
// Monomial pattern: t_i=k-1 for i!=z, t_z=0.  Lason grid formula:
// coef = sum over grid points c (c_z=0, other c_i a permutation of 1..k-1)
//        P(c) / prod_i phi_i(c_i),  phi_i(c)=(-1)^{k-1-c} c! (k-1-c)! (i!=z), phi_z=1.
// Usage: hito4_coef k z prime [fixed values for first assigned positions...]
// Prints sum mod prime, leaf count, seconds.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int K, Z;
static long long MOD;
static long long invphi[32];
static int cval[32];
static long long pref[33];
static long long total;
static long long leaves;
static long long modpow(long long a, long long e){ long long r=1; a%=MOD; if(a<0)a+=MOD; while(e){ if(e&1)r=r*a%MOD; a=a*a%MOD; e>>=1;} return r; }

// multiply factors that become determined when position i (value v) is assigned,
// given positions < i assigned (z counted as assigned with value 0 when passed).
static long long factors_at(int i, int v){
    long long f = 1;
    for(int j=0;j<i;j++){ int d = v - cval[j]; f = f * ((d%MOD+MOD)%MOD) % MOD; }
    // intervals [s,i], s>=1 (0-indexed), length>=2: s_j-s_i, i>=1
    long long run = v;
    for(int s=i-1;s>=1;s--){ run += cval[s]; long long m = ((run%MOD)+MOD)%MOD; f = f*m%MOD; }
    // if next position is z, factors ending at z become determined now
    if(i+1==Z){
        for(int j=0;j<Z;j++){ int d = -cval[j]; f = f * ((d%MOD+MOD)%MOD) % MOD; }
        long long run2 = 0;
        for(int s=Z-1;s>=1;s--){ run2 += cval[s]; long long m=((run2%MOD)+MOD)%MOD; f=f*m%MOD; }
    }
    return f;
}
static void dfs(int i, int usedmask, long long prod){
    if(i==K){ total = (total + prod) % MOD; leaves++; return; }
    if(i==Z){ cval[i]=0; dfs(i+1, usedmask, prod); return; }
    for(int v=1; v<K; v++){
        if(usedmask & (1<<v)) continue;
        cval[i]=v;
        long long np = prod * factors_at(i,v) % MOD * invphi[v] % MOD;
        dfs(i+1, usedmask | (1<<v), np);
    }
}
int main(int argc, char**argv){
    if(argc<4){ fprintf(stderr,"usage: k z prime [fixed...]\n"); return 1; }
    K=atoi(argv[1]); Z=atoi(argv[2]); MOD=atoll(argv[3]);
    // factorials and invphi
    long long fact[32]; fact[0]=1; for(int i=1;i<32;i++) fact[i]=fact[i-1]*i%MOD;
    for(int c=1;c<K;c++){
        long long phi = fact[c]*fact[K-1-c]%MOD;
        if( (K-1-c)&1 ) phi = (MOD-phi)%MOD;
        invphi[c] = modpow(phi, MOD-2);
    }
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    // fixed prefix: values for first assigned (non-z) positions, in order
    int usedmask=0; long long prod=1; int i=0; int ai=4;
    while(i<K && ai<argc){
        if(i==Z){ cval[i]=0; i++; continue; }
        int v=atoi(argv[ai++]); cval[i]=v; usedmask|=(1<<v);
        prod = prod * factors_at(i,v) % MOD * invphi[v] % MOD;
        i++;
    }
    dfs(i, usedmask, prod);
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double sec = (t1.tv_sec-t0.tv_sec) + (t1.tv_nsec-t0.tv_nsec)/1e9;
    printf("k=%d z=%d mod=%lld coef_mod=%lld leaves=%lld seconds=%.3f\n", K,Z,MOD,total,leaves,sec);
    return 0;
}
