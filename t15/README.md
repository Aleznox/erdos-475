# Erdős #475 (Graham): every 15-element set in a prime field has a valid ordering

## Claim

Let `p` be prime and `A ⊆ F_p \ {0}` with `|A| = 15`. Then `A` has an
ordering `a_1, ..., a_15` whose nonempty partial sums
`a_1, a_1+a_2, ..., a_1+...+a_15` are pairwise distinct in `F_p`.

This is the `t = 15` case of Graham's rearrangement conjecture
(Erdős problem #475). It does not resolve #475, which asks for every
size `t`. The proof is computer-assisted: two exact integer
coefficients are computed by a subset dynamic program (below) and
their gcd is 8. It continues the `t = 14` computation in this
repository (gcd 4) and the `t = 13` computation claimed by Gihyo
Jung (gcd 24, verified in the `t = 14` package).

## Proof via two coefficients

For `t = 15` consider, in variables `x_1, ..., x_15`,

```
P(x) = prod_{i<j} (x_j - x_i) * prod_{2<=s<e<=15} (x_s + ... + x_e).
```

`deg P = 105 + 91 = 196 = 14^2`. If `x` is a permutation of `A` and
`P(x) != 0`, the ordering is valid: the Vandermonde factor makes the
`x_i` distinct, and for partial sums `s_m < s_n` the difference
`s_n - s_m = x_{m+1} + ... + x_n` is either a single element of `A`
(nonzero) or an interval factor of `P` with start `m+1 >= 2`
(nonzero).

Take the two monomials of degree 196 with exponent 14 off one
position and 0 at that position, for positions `z = 15` and
`z = 14`. Their exact coefficients in `P`, computed as described
below, are

```
coef(z=15) = 82230178578598970608909051694158528
coef(z=14) = 265396735758562745874185659281154504
gcd        = 8
```

A 15-element subset of `F_p \ {0}` forces `p >= 17`, so `p` is odd
and does not divide both coefficients; at least one coefficient is
nonzero in `F_p`. Fix that monomial, with zero-exponent position
`z`, and apply Alon's Combinatorial Nullstellensatz with `S_i = A`
for `i != z` (`|S_i| = 15 > 14`) and `S_z = {a}` for any `a in A`
(`|S_z| = 1 > 0`). Since `deg P` equals the sum of the exponents and
the coefficient is nonzero mod `p`, there is a point
`x in prod S_i` with `P(x) != 0`: a valid ordering of `A` with `a`
in position `z`. ∎

## The coefficients as permutation sums

By the grid coefficient formula of Lasoń (see also
Karasev–Petrov), for a monomial with exponents `14` off position
`z` and `0` at `z`,

```
coef = sum_c P(c) / prod_{i != z} phi(c_i),
```

summed over grid points `c` that are permutations of
`{0, 1, ..., 14}` with `c_z = 0`, where
`phi(v) = (-1)^{14-v} v! (14-v)!`. Two factors are
permutation-independent: the Vandermonde factor of `P(c)` is
`sign(c) * prod_{0<=a<b<=14} (b-a)`, and
`prod_{i != z} phi(c_i) = prod_{v=1}^{14} phi(v)`. Hence
`coef = C * S_z` with a known rational constant `C` (the same for
both `z`; `dp475.cpp` evaluates it modulo each prime) and

```
S_z = sum_c sign(c) * prod_{2<=s<e<=15} (c_s + ... + c_e).
```

Direct summation has `14!` terms per pattern. The subset DP below
computes `S_15` and `S_14` modulo six 64-bit primes in about
40 seconds per prime; CRT with a Cauchy bound on the coefficients
(see `combine.py`) recovers the exact integers. The sixth prime is
a consistency check only.

## Subset dynamic program

For a subset `M ⊆ {1, ..., 14}` of size `m`, write `R = 15 - m`,
`S_M = sum(M)`, and for an ordering `pi` of `M` write `y_a` for its
partial sums and

```
internal(pi) = prod_{1<=a<b<=m, b>=a+2} (y_b - y_a).
```

Define a polynomial in `R` variables

```
D_M(u_1,...,u_R) = sum_pi sign(pi) internal(pi)
                     prod_{t=1}^R prod_{a=1}^m (u_t - y_a).
```

Since `y_m = S_M`, every term contains `prod_t (u_t - S_M)`, so
`D_M = prod_t (u_t - S_M) * E_M(u)` for a polynomial `E_M`, which
is symmetric in `u` of degree at most `m-1` in each variable. We
store `E_M` in the elementary-symmetric monomial basis
`prod_j e_j(u)^{a_j}` with `sum a_j <= m-1`.

Transition: group the orderings of `M` by their last element `d`,
and write `M' = M \ {d}`. For an ordering `(pi', d)`,

```
internal(pi',d) = internal(pi') * prod_{a<=m-2} (S_M - y_a),
```

and `prod_{a<m} (S_M - y_a) = d * prod_{a<=m-2} (S_M - y_a)`
(the `a = m-1` factor is `d`). Hence, with
`sign(pi',d) = sign(pi') * (-1)^{#{x in M' : x > d}}`,

```
E_M(u) = sum_{d in M} (-1)^{#{x in M' : x > d}}
           * prod_{t=1}^R (u_t - S_{M'}) * E_{M'}(u_1,...,u_R, S_M).
```

The base case is `E_{ {d} } = 1`. `dp475.cpp` implements this
transition modulo a prime `2^64 - c`: substituting `u_{R+1} = S_M`
into the `e`-basis of `E_{M'}` uses
`e_j(u_1,...,u_R,S_M) = e_j(u) + S_M e_{j-1}(u)`, and multiplying
by `prod_t (u_t - S_{M'})` is expansion in the `e_j(u)`. All
operations are integer operations; no division occurs.

Extracting the two sums:

- `z = 15`: here `c = (pi, 0)` with `pi` an ordering of
  `{1,...,14}`, `sign(c) = sign(pi)`, and the interval product is
  `internal(pi) * prod_{a<14} (S_M - y_a)` with `M = {1,...,14}`.
  That is exactly `E_M` (a constant, since `R = 1`):
  `S_15 = E_{ {1,...,14} }`.
- `z = 14`: here `c = (pi, 0, d)` with `pi` an ordering of
  `M = {1,...,14} \ {d}`. The interval product is
  `internal(pi) * prod_{a<=12} (S_M - y_a)
                 * prod_{a<=13} (S_M + d - y_a)`,
  and differentiating `D_M(u,v) = (u-S_M)(v-S_M) E_M(u,v)` in `u`
  at `u = S_M`, `v = S_M + d` shows the sum over `pi` equals
  `d * E_M(S_M, S_M + d)`. With the sign of the last two entries,
  `S_14 = sum_d -(-1)^{#{x in M : x > d}} d E_M(S_M, S_M+d)`,
  which `dp475.cpp` evaluates from the `m = 13` DP level.

## Exactness of the CRT reconstruction

`combine.py` bounds each coefficient by Cauchy's estimate with
explicit radii (listed in the script, checked with exact rational
arithmetic): `|coef(z=15)| < 2^284` and `|coef(z=14)| < 2^278`.
The product of the first five primes used exceeds `2^319`, so
signed CRT reconstruction from those five residues is exact; the
sixth prime's residues are checked against the result.

## Independent checks

- `verify_small.py`: an exact-arithmetic Python implementation of
  the same DP (no shared code with `dp475.cpp`) reproduces, for
  `K = 4..8`, both coefficients from a direct brute-force Lasoń
  permutation sum, and for `K = 9` the values `366468` and `92412`.
- Control at `K = 14`: `dp475 14 1` gives residues matching the
  `t = 14` coefficients `-33901235833923760236582587848` and
  `-19925226375840768403280356116` computed by the independent
  shard summation in this repository.
- The sixth prime (mode 6) residues match the CRT result from the
  first five primes.

## Prior work and credit

- `t <= 12` for all primes: Costa–Pellegrini (2020), refereed.
- `t = 13`: claimed by Gihyo Jung (github.com/swiri0921-bit/graham-13,
  28 Dec 2026, unrefereed); verified as a control in the `t = 14`
  package, credit to Jung.
- `t = 14`: this repository (Aleznox), submitted 30 Dec 2026.
- Method: Alon's Combinatorial Nullstellensatz; grid coefficient
  formula of Lasoń, cf. Karasev–Petrov, as used by Costa–Pellegrini
  and Jung. The subset DP above is the new computational step here.
- A stronger bound `t <= 20` in all finite abelian groups was
  claimed by Costa–Della Fiore–Fontana–Vena (arXiv:2603.20961,
  Mar 2026). A public audit (erdosproblems.ai wiki,
  `graham_small_set_search`) reports that its search omits branches
  and does not establish the stated theorems; we therefore record
  `t = 15` over prime fields as independently proved here, without
  claiming priority over that preprint if its proof is repaired.

## Reproduce

```
g++ -O3 -march=native -fopenmp -o dp475 dp475.cpp
python3 verify_small.py          # exact small cases, seconds
./dp475 14 1                     # control: t=14 residues
for i in 1 2 3 4 5 6; do ./dp475 15 $i > dp15-prime$i.log; done
python3 combine.py               # CRT, bound check, gcd = 8
```

Each `dp475 15 i` run took about 35–45 s on the machine used here
(AMD EPYC, OpenMP). Residue logs used for the claim are in
`results.txt`.

## Disclosure

Prepared by Aleznox with AI assistance (Muse, by Meta): the
computation, code and this write-up were produced by the AI under
the submitter's direction; the mathematical argument above is
stated in full so it can be checked independently of that. Code is
MIT-licensed (see LICENSE).
