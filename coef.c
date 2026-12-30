// Own implementation, H5 optimization of hito4_coef.c (Graham #475).
// Coefficient of monomial t_i=k-1 (i!=z), t_z=0 in
//   P(x)=prod_{i<j}(x_j-x_i) * prod_{intervals [s,e], s>=1, e>s}(x_s+...+x_e)
// via Lason grid sum over permutations c of {0,...,k-1} with c_z=0:
//   coef = V / D * S,
//   V = prod_{0<=a<b<k}(b-a)              (Vandermonde of sorted values)
//   D = prod_{v=1}^{k-1} (-1)^{k-1-v} v! (k-1-v)!   (prod of phi over values)
//   S = sum_c sign(c) * prod_{intervals [s,e], s>=1, e>s} (c_s+...+c_e)
// V and D are permutation-independent, so the DFS only accumulates the
// interval product and the permutation sign, shared across 9 primes
// near 2^31 (compile-time constants, so % compiles to reciprocal
// multiplication, no division instruction).  Interval factors ending at
// position i are suffix sums of lengths 2..i, maintained incrementally
// per depth; they are grouped into chunks < 2^32 before reducing.
// Bound: |coef| <= 2^{k(k-1)/2} * prod_{intervals} length  (L1 norm of P);
// for k=14 that is < 2^270.1, and the 9 primes multiply to > 2^278.9,
// so CRT recovers the exact signed coefficient.
// Usage: hito5_coef k z [fixed values for first assigned non-z positions...]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static const uint32_t PRIMES[9] = {
    2147483647u, 2147483629u, 2147483587u, 2147483579u, 2147483563u,
    2147483549u, 2147483543u, 2147483497u, 2147483489u
};
#define NPRIMES 9

static int K, Z;
static int suf[32][32];          // suf[i][L] = sum of last L assigned before position i
static __int128 total[NPRIMES];  // signed sum of sign*interval-product residues
static long long leaves;

typedef struct { uint32_t p[NPRIMES]; } Prod;

// One assignment step at position i with value v.  Writes suffix row i+1,
// returns new parity via *parity_out, fills *out.
static inline void step(int i, int v, int usedmask, const Prod *in, int parity,
                        Prod *out, int *parity_out) {
    // inversions added: previous values > v
    int greater = (v == 0) ? __builtin_popcount((unsigned)usedmask)
                           : __builtin_popcount((unsigned)(usedmask & (~0u << (v + 1))));
    *parity_out = parity ^ (greater & 1);
    // suffix sums for next depth and interval factors ending at i (lengths 2..i)
    suf[i + 1][1] = v;
    uint64_t chunks[4];
    int nchunk = 0;
    uint64_t chunk = 1;
    for (int L = 2; L <= i + 1; L++) {
        int s = v + suf[i][L - 1];
        suf[i + 1][L] = s;
        if (L <= i) {  // interval [i-L+1, i] with start >= 1
            if (chunk > (1ULL << 32) / (uint64_t)s) { chunks[nchunk++] = chunk; chunk = 1; }
            chunk *= (uint64_t)s;
        }
    }
    if (chunk > 1 || nchunk == 0) chunks[nchunk++] = chunk;
// Literal moduli.  A hand-rolled 2^31-D folding reduction was tried
// and was slower in context (15.5s vs 12.4s per shard), so plain %
// stays; div throughput across the 9 independent primes wins.
#define APPLY(J, P) do { \
        uint64_t p = in->p[J]; \
        for (int c = 0; c < nchunk; c++) p = (p * chunks[c]) % (P); \
        out->p[J] = (uint32_t)p; \
    } while (0)
    APPLY(0, 2147483647ULL); APPLY(1, 2147483629ULL); APPLY(2, 2147483587ULL);
    APPLY(3, 2147483579ULL); APPLY(4, 2147483563ULL); APPLY(5, 2147483549ULL);
    APPLY(6, 2147483543ULL); APPLY(7, 2147483497ULL); APPLY(8, 2147483489ULL);
#undef APPLY
}

static void dfs(int i, int usedmask, Prod prod, int parity) {
    if (i == K) {
        if (parity) { for (int j = 0; j < NPRIMES; j++) total[j] -= prod.p[j]; }
        else        { for (int j = 0; j < NPRIMES; j++) total[j] += prod.p[j]; }
        leaves++;
        return;
    }
    if (i == Z) {
        Prod np; int npar;
        step(i, 0, usedmask, &prod, parity, &np, &npar);
        dfs(i + 1, usedmask, np, npar);
        return;
    }
    for (int v = 1; v < K; v++) {
        if (usedmask & (1 << v)) continue;
        Prod np; int npar;
        step(i, v, usedmask, &prod, parity, &np, &npar);
        dfs(i + 1, usedmask | (1 << v), np, npar);
    }
}

static long long modpow_ll(long long a, long long e, long long mod) {
    long long r = 1; a %= mod; if (a < 0) a += mod;
    while (e) { if (e & 1) r = r * a % mod; a = a * a % mod; e >>= 1; }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: k z [fixed...]\n"); return 1; }
    K = atoi(argv[1]); Z = atoi(argv[2]);
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    Prod prod; for (int j = 0; j < NPRIMES; j++) prod.p[j] = 1;
    int usedmask = 0, parity = 0, i = 0, ai = 3;
    memset(suf, 0, sizeof(suf));
    while (i < K && ai < argc) {
        if (i == Z) {
            Prod np; int npar; step(i, 0, usedmask, &prod, parity, &np, &npar);
            prod = np; parity = npar; i++; continue;
        }
        int v = atoi(argv[ai++]);
        Prod np; int npar; step(i, v, usedmask, &prod, parity, &np, &npar);
        prod = np; parity = npar; usedmask |= (1 << v); i++;
    }
    dfs(i, usedmask, prod, parity);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double sec = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    printf("k=%d z=%d leaves=%lld seconds=%.3f\n", K, Z, leaves, sec);
    for (int j = 0; j < NPRIMES; j++) {
        long long mod = PRIMES[j];
        long long smod = (long long)(total[j] % mod); if (smod < 0) smod += mod;
        // V and D modulo prime
        long long V = 1;
        for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++) V = V * (b - a) % mod;
        long long fact[32]; fact[0] = 1;
        for (int t = 1; t < 32; t++) fact[t] = fact[t - 1] * t % mod;
        long long D = 1;
        for (int v = 1; v < K; v++) {
            long long phi = fact[v] * fact[K - 1 - v] % mod;
            if ((K - 1 - v) & 1) phi = (mod - phi) % mod;
            D = D * phi % mod;
        }
        long long coef = smod * V % mod * modpow_ll(D, mod - 2, mod) % mod;
        printf("prime=%lld S_mod=%lld coef_mod=%lld\n", mod, smod, coef);
    }
    return 0;
}
