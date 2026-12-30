# Erdős #475 (Graham): every 14-element set in a prime field has a valid ordering

## Claim

Let `p` be prime and `A ⊆ F_p \ {0}` with `|A| = 14`. Then `A` has an
ordering `a_1, ..., a_14` whose nonempty partial sums
`a_1, a_1+a_2, ..., a_1+...+a_14` are pairwise distinct in `F_p`.

This is the `t = 14` case of Graham's rearrangement conjecture
(Erdős problem #475). It does not resolve #475, which asks for every
size `t`. The proof is computer-assisted: two exact integer
coefficients are computed and their gcd is 4.

## Proof

For `t = 14` consider, in variables `x_1, ..., x_14`,

```
P(x) = prod_{i<j} (x_j - x_i) * prod_{2<=s<e<=14} (x_s + ... + x_e).
```

`deg P = 91 + 78 = 169 = 13^2`. If `x` is a permutation of `A` and
`P(x) != 0`, the ordering is valid: the Vandermonde factor makes the
`x_i` distinct, and for partial sums `s_m < s_n` the difference
`s_n - s_m = x_{m+1} + ... + x_n` is either a single element of `A`
(nonzero) or an interval factor of `P` with start `m+1 >= 2`
(nonzero).

Take the two monomials of degree 169

```
m_13 = x_1^13 ... x_13^13            (exponent 0 at position 14)
m_12 = x_1^13 ... x_12^13 x_14^13    (exponent 0 at position 13)
```

Their exact coefficients in `P`, computed as described below, are

```
coef(m_13) = -33901235833923760236582587848
coef(m_12) = -19925226375840768403280356116
gcd        = 4
```

A 14-element subset of `F_p \ {0}` forces `p >= 17`, so `p` is odd
and does not divide both coefficients; at least one coefficient is
nonzero in `F_p`. Fix that monomial, with zero-exponent position `z`,
and apply Alon's Combinatorial Nullstellensatz with `S_i = A` for
`i != z` (`|S_i| = 14 > 13`) and `S_z = {a}` for any `a in A`
(`|S_z| = 1 > 0`). Since `deg P` equals the sum of the exponents and
the coefficient is nonzero mod `p`, there is a point
`x in prod S_i` with `P(x) != 0`: a valid ordering of `A` with `a` in
position `z`. ∎

## Computation of the coefficients

By the grid coefficient formula of Lasoń (see also Karasev–Petrov),
for a monomial with exponents `13` off position `z` and `0` at `z`,

```
coef = sum_c P(c) / prod_{i != z} phi(c_i),
```

summed over grid points `c` that are permutations of `{0, 1, ..., 13}`
with `c_z = 0`, where `phi(v) = (-1)^{13-v} v! (13-v)!`.
Two factors are permutation-independent: the Vandermonde factor of
`P(c)` is `sign(c) * prod_{0<=a<b<=13} (b-a)`, and
`prod_{i != z} phi(c_i) = prod_{v=1}^{13} phi(v)`. Hence
`coef = (V/D) * S` with

```
S = sum_c sign(c) * prod_{2<=s<e<=14} (c_s + ... + c_e),
```

which is what `coef.c` accumulates, simultaneously modulo the nine
primes `2147483647, 2147483629, 2147483587, 2147483579, 2147483563,
2147483549, 2147483543, 2147483497, 2147483489` (product `> 2^278.9`).
The coefficient bound `|coef| <= 2^91 * prod_{intervals} length
< 2^270.1` (the `L1` norm of `P`) makes CRT reconstruction exact;
`combine.py` checks the bound, the leaf count `13!` per pattern, and
every residue.

The sum is split into 156 shards per pattern (first two assigned
values); `run_shards.sh` recomputes all 312 shards with checkpointing
(about 65 core-minutes total; each shard ~12 s on one core of the
machine used here, an AMD EPYC). Shard outputs used for the claim are
in `shards.txt`; `results.txt` records the reconstructed coefficients.

## Independent checks

- `verify_small.py`: for `k = 3..9` and every zero-exponent position,
  the coefficients from `coef.c` agree modulo all nine primes with an
  independent exact polynomial DP (no shared code).
- `coef_simple.c` is a second, direct implementation of the Lasoń sum
  (one prime, no simplification). It agrees with `coef.c` on full
  `k = 10, 11` runs and on individual `k = 14` shards, e.g.
  `z=12, first values 5,7`: `coef_mod = 1910113053` (mod 2147483647)
  from both programs; `z=13, first values 9,4`: `600773120` from both.
- Control at `k = 13`: the same pipeline gives coefficients
  `-18030683474081274074352` and `-9941447271978196514328` with
  gcd 24, reproducing the `t = 13` computation claimed by Gihyo Jung
  (github.com/swiri0921-bit/graham-13, 28 Dec 2026), which we thereby
  verify. The `t = 13` step is Jung's; `t = 14` here is the next step
  of the same method.

## Prior work and credit

- `t <= 12` for all primes: Costa–Pellegrini (2020), refereed.
- `t = 13`: claimed by Gihyo Jung (repo above, unrefereed); verified
  here as a control, credit to Jung.
- Method: Alon's Combinatorial Nullstellensatz; grid coefficient
  formula of Lasoń, cf. Karasev–Petrov, as used by Costa–Pellegrini
  and Jung.
- A stronger bound `t <= 20` in all finite abelian groups was claimed
  by Costa–Della Fiore–Fontana–Vena (arXiv:2603.20961, Mar 2026). A
  public audit (erdosproblems.ai wiki, `graham_small_set_search`)
  reports that its search omits branches and does not establish the
  stated theorems; we therefore record `t = 14` over prime fields as
  independently proved here, without claiming priority over that
  preprint if its proof is repaired.

## Reproduce

```
gcc -O3 -march=native -o coef coef.c
gcc -O3 -march=native -o coef_simple coef_simple.c
python3 verify_small.py        # exact small cases, seconds
./run_shards.sh                # 312 shards, checkpointed in shards/
python3 combine.py             # CRT, coefficients, gcd = 4
```

## Disclosure

Prepared by Aleznox with AI assistance (Muse, by Meta): the
computation, code and this write-up were produced by the AI under the
submitter's direction; the mathematical argument above is stated in
full so it can be checked independently of that. Code is MIT-licensed
(see LICENSE).
