#!/usr/bin/env python3
"""Exact small-case check of the subset DP in dp475.cpp.

Independent Python implementation (exact integers, dict polynomials
in the elementary-symmetric basis) of the E_M dynamic program,
compared against a direct brute-force Lason permutation sum for
K = 4..8 and against known values for K = 9.
"""
import itertools, math
from collections import defaultdict
from fractions import Fraction


def transition(A, Rold, Sold, Snew, sign):
    """E_old (Rold vars) -> contribution to E_new (Rold-1 vars)."""
    cur = dict(A)
    for j in range(1, Rold + 1):
        nxt = defaultdict(int)
        for exp, coeff in cur.items():
            aj = exp[j - 1]
            t_values = [0] if j == Rold else range(aj + 1)
            for t in t_values:
                c = coeff * math.comb(aj, t) * Snew ** (aj - t)
                e = list(exp)
                e[j - 1] = t
                if j > 1:
                    e[j - 2] += aj - t
                nxt[tuple(e)] += c
        cur = dict(nxt)
    Rnew = Rold - 1
    out = defaultdict(int)
    for exp, coeff in cur.items():
        assert exp[-1] == 0
        base = exp[:-1]
        for j in range(Rnew + 1):
            c = coeff * (-Sold) ** (Rnew - j) * sign
            e = list(base)
            if j >= 1:
                e[j - 1] += 1
            out[tuple(e)] += c
    return dict(out)


def dp_coefs(K):
    gaps = list(range(1, K))
    dp = {(d,): {tuple([0] * (K - 1)): 1} for d in gaps}
    dp_second = None
    if K - 1 == K - 2:
        dp_second = dp
    for m in range(2, K):
        ndp = {}
        for mask in itertools.combinations(gaps, m):
            Snew = sum(mask)
            total = defaultdict(int)
            for d in mask:
                old = tuple(x for x in mask if x != d)
                sign = (-1) ** sum(1 for x in old if x > d)
                contrib = transition(dp[old], K - (m - 1),
                                     sum(old), Snew, sign)
                for exp, c in contrib.items():
                    total[exp] += c
            ndp[mask] = {e: c for e, c in total.items() if c != 0}
        dp = ndp
        if m == K - 2:
            dp_second = dp
    Efinal = dp[tuple(gaps)].get((0,), 0)
    S_last = ((-1) ** (K - 1)) * Efinal
    S_second = 0
    for d in gaps:
        M = tuple(x for x in gaps if x != d)
        SM = sum(M)
        e1, e2 = 2 * SM + d, SM * (SM + d)
        eval_ = sum(c * e1 ** exp[0] * e2 ** exp[1]
                    for exp, c in dp_second[M].items())
        sign = ((-1) ** (K - 2)) * (-1) ** sum(1 for x in M if x > d)
        S_second += sign * d * eval_
    Vgrid = 1
    for a in range(K):
        for b in range(a + 1, K):
            Vgrid *= b - a
    Dden = 1
    for v in range(1, K):
        Dden *= math.factorial(v) * math.factorial(K - 1 - v)
    C = Fraction(((-1) ** ((K - 1) * (K - 2) // 2)) * Vgrid, Dden)
    return C * S_last, C * S_second


def brute_coefs(K):
    out = []
    for zpos in (K - 1, K - 2):
        S = 0
        for pi in itertools.permutations(range(K)):
            if pi[zpos] != 0:
                continue
            inv = sum(1 for i in range(K) for j in range(i + 1, K)
                      if pi[i] > pi[j])
            sign = -1 if inv % 2 else 1
            y, s = [], 0
            for d in pi:
                s += d
                y.append(s)
            internal = 1
            for a in range(K):
                for b in range(a + 2, K):
                    internal *= y[b] - y[a]
            S += sign * internal
        Vgrid = 1
        for a in range(K):
            for b in range(a + 1, K):
                Vgrid *= b - a
        Dden = 1
        for v in range(1, K):
            Dden *= math.factorial(v) * math.factorial(K - 1 - v)
        C = Fraction(((-1) ** ((K - 1) * (K - 2) // 2)) * Vgrid, Dden)
        out.append(C * S)
    return tuple(out)


def main():
    for K in range(4, 9):
        dp = dp_coefs(K)
        brute = brute_coefs(K)
        assert dp == brute, (K, dp, brute)
        print(f"K={K} coef_last={dp[0]} coef_second={dp[1]} OK")
    dp9 = dp_coefs(9)
    assert dp9 == (366468, 92412), dp9
    print(f"K=9 coef_last={dp9[0]} coef_second={dp9[1]} OK")
    print("PASS")


if __name__ == "__main__":
    main()
