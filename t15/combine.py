#!/usr/bin/env python3
"""CRT reconstruction of the t=15 coefficients from dp475 residue logs.

Reads dp15-prime1.log .. dp15-prime6.log (output of ./dp475 15 i),
reconstructs both coefficients from the first five primes, checks
the Cauchy bound that makes the reconstruction exact, verifies the
sixth prime's residues, and prints the gcd.
"""
import math, os, re
from fractions import Fraction

PRIMES = [18446744073709551557, 18446744073709551533,
          18446744073709551521, 18446744073709551437,
          18446744073709551427, 18446744073709551359]

# Cauchy radii for the two monomials (z = zero-exponent position,
# 0-indexed). Bound: |coef| <= prod_{i<j}(r_i+r_j)
#   * prod_{2<=s<e}(r_s+...+r_e) / prod_{i!=z} r_i^14.
RADII = {
    14: [1000, 2.651, 1.574, 1.168, 0.960, 0.841, 0.773, 0.738,
         0.731, 0.749, 0.794, 0.876, 1.010, 1.203, 0.001],
    13: [1000, 2.637, 1.559, 1.152, 0.944, 0.824, 0.754, 0.717,
         0.706, 0.718, 0.754, 0.816, 0.893, 0.001, 1.990],
}


def radii_bound(z):
    r = [Fraction(str(x)) for x in RADII[z]]
    k = 15
    B = Fraction(1)
    for i in range(k):
        for j in range(i + 1, k):
            B *= r[i] + r[j]
    for a in range(1, k):
        t = Fraction(0)
        for e in range(a, k):
            t += r[e]
            if e > a:
                B *= t
    for i in range(k):
        if i != z:
            B /= r[i] ** (k - 1)
    return B


def crt(pairs):
    x, M = 0, 1
    for r, p in pairs:
        x += M * (((r - x) * pow(M, -1, p)) % p)
        M *= p
        x %= M
    return (x - M if x > M // 2 else x), M


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    data = {}
    for i, p in enumerate(PRIMES, 1):
        txt = open(os.path.join(base, f"dp15-prime{i}.log")).read()
        data[i] = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", txt)}
    coefs = {}
    for key, z in (("coef_last_mod", 14), ("coef_second_mod", 13)):
        val, M = crt([(data[i][key], PRIMES[i - 1]) for i in range(1, 6)])
        B = radii_bound(z)
        assert B < M // 2, (key, float(B), M.bit_length())
        assert abs(val) < B, (key, val)
        assert val % PRIMES[5] == data[6][key], key
        print(f"{key}: {val}")
        print(f"  Cauchy bound < 2^{math.log2(float(B)):.1f}, "
              f"modulus product > 2^{M.bit_length() - 1}, "
              f"sixth prime OK")
        coefs[key] = val
    g = math.gcd(coefs["coef_last_mod"], coefs["coef_second_mod"])
    print(f"gcd = {g}")
    assert g == 8
    print("t=15 proved for every prime p >= 17")


if __name__ == "__main__":
    main()
