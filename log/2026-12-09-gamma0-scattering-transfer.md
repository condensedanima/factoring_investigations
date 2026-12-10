# Gamma_0(N) low-height scattering and the Mayer transfer operator

Finite checks and the identified obstruction for Approach 1 (dynamical /
transfer-operator track) on balanced `N = p q`, `p,q` odd distinct primes.

All numerics below are produced by

```
python3 checks/gamma0_scattering_transfer.py
```

(exit 0, 20.6 s wall on the final run; Python 3.14, sympy 1.14.0,
numpy 2.5.4, mpmath 1.4.1, `mp.dps = 30`).  The script prints every table
quoted here.  Finite checks are controls, not proofs; the identities of
Section 1 are proved by hand and then checked numerically.

Notation: `L = log N`, `delta = log(q/p)`, `x = delta/L`,
`A = (p-1)(q-1) = N - 2 sqrt(N) cosh(xL/2) + 1`,
`phi_1(s) = sqrt(pi) Gamma(s-1/2)/Gamma(s) * zeta(2s-1)/zeta(2s)`.

---

## 1. Verified identities

### 1.1 Constant term and the diagonal scattering entry

For `Re s > 1`, with

```
E_inf^N(z,s) = (1/2) sum_{(c,d)=1, N|c} y^s / |c z + d|^{2s}
```

(the Eisenstein series at cusp infinity of `Gamma_0(N)`), averaging over
`x = Re z` gives exactly

```
avg_x E_inf^N = y^s
  + sqrt(pi) Gamma(s-1/2)/Gamma(s)
    * ( sum_{N|c} varphi(c) c^{-2s} ) y^{1-s}.
```

Derivation (used and checked): the `c=0` term contributes `y^s`; for
`c>0`, substitute `v = c x + d` and integrate over `x in [0,1]`.  For each
`c` the intervals `[d, d+c]` over all integers `d` cover each `v` exactly
`c` times, and among the `c` covering integers exactly `varphi(c)` are
coprime to `c`; hence the `d`-sum with `(c,d)=1` contributes
`varphi(c) * integral_R (v^2 + c^2 y^2)^{-s} dv`, which is
`varphi(c) c^{-2s} * sqrt(pi) Gamma(s-1/2)/Gamma(s)`.  Therefore

```
phi_{inf,inf}^{Gamma_0(N)}(s)
   = sqrt(pi) Gamma(s-1/2)/Gamma(s) * sum_{N|c} varphi(c) c^{-2s}.
```

Dividing by `phi_1(s)` gives the ratio

```
D_N(s) = ( sum_{N|c} varphi(c) c^{-2s} )
       / ( sum_{c>=1} varphi(c) c^{-2s} )
       = prod_{r|N} (r-1)/(r^{2s}-1)
       = (p-1)(q-1) / ((p^{2s}-1)(q^{2s}-1)).
```

Checks:

* symbolic Euler-factor simplification with sympy: `[ratio - target] = 0`
  (`PASS = True`);
* truncated Dirichlet sums at `C = 60000`, `Re s > 1`, relative error vs
  `zeta(2s-1)/zeta(2s) * D_N(s)`:
  `N=15,s=1.5: 1.24e-4`; `N=15,s=2.0: 1.98e-8`;
  `N=15,s=2.2+0.7i: 5.68e-10`; `N=21,s=1.5: 1.71e-4`;
  `N=35,s=2.0: 9.88e-8`; `N=55,s=2.2: 1.27e-8`;
  `N=77,s=1.5: 5.84e-4`.  These are truncation tails, not proofs.
* direct lattice-sum constant term (independent of the algebra), average
  over `x` by 40-point Gauss-Legendre, `c = N k`, `k <= 24`, `|d| <= 400`,
  `s = 2.2`, `y = 1.3`:
  `N=15: 6.18731e-5` vs formula `6.18923e-5` (rel. 3.1e-4);
  `N=21: 2.10975e-5` vs `2.11097e-5` (5.8e-4);
  `N=35: 4.42108e-6` vs `4.42868e-6` (1.7e-3).
  The `y`-scaling ratio `(value(y2)/value(y)) / (y2/y)^{1-s}` is
  `0.99876` to `0.99983` for `y2/y = 1.7/1.3`.
* `phi_{inf,inf}/phi_1 = D_N` agrees to `< 1e-25` for
  `N in {15,21,35,55,77}` and `s in {1.5, 2.2+0.7i, i/log N}`.

### 1.2 Readout forms

For `s = i t` (`t` real, at poles omitted),

```
D_N(i t) = A / (2 (cos(tL) - cos(t delta))) * exp(-i t L).
```

The phase `exp(-i t L)` is public from `N`; the modulus is
`A / (2 |cos(tL)-cos(t delta)|)`.  Verified in 30-digit arithmetic to
relative error `<= 3e-30` at `c = tL in {1, 2, 7.3}`, for
`(p,q) = (3,5)` and `(1000003,1299709)`; `Im(exp(i t L) D_N(i t))` is
`<= 7.2e-21`.  For `s = sigma + i t`, `sigma > 0`, the same closed form is

```
D_N(s) = (p-1)(q-1) / ((p^{2 sigma+2 i t}-1)(q^{2 sigma+2 i t}-1)),
```

and is pole-free off the imaginary axis.

---

## 2. Precision and height of the readout

Take `p = 1000003`, `q = 1299709`,
`N = 1299712899127`, `L = 27.8931645092`,
`delta = 0.262137393261`, `x = 0.00939790797758`.  Pinning the integer `p`
requires `Delta delta < 1/p`, i.e. `Delta x < 1/(pL) = 3.5851e-8`.

### 2.1 Local conditioning

At height `t = c/L` the public-phase observable is

```
R(x;c) = A(x) / (2 (cos c - cos(c x))),
A(x) = N - 2 sqrt(N) cosh(xL/2) + 1.
```

A relative error `eps` in `R` gives `Delta x = eps / |dlogR/dx|`, with

```
dlogR/dx = A'(x)/A(x) + c sin(cx)/(cos c - cos(cx)),
A'(x) = -sqrt(N) L sinh(xL/2).
```

Observed values at the true `x` (`eps` needed to pin `p`):

| `c = tL` | `|dlogR/dx|` | `eps` (pin `p`) |
|---|---|---|
| 1 | 2.0442e-2 | 7.33e-10 |
| 2 | 2.6544e-2 | 9.52e-10 |
| 16 | 1.2314 | 4.41e-8 |
| 256 | 244.90 | 8.78e-6 |
| 1024 | 102.72 | 3.68e-6 |
| 4096 | 2.8242e4 | 1.01e-3 |

At `c = 1` this is `eps ~ 2.175 delta/(p L^2)` (the `2.175` is
`2/|cos 1 - 1|` up to the derivative of the numerator), i.e. about
`log_2(1/eps) ~ 30.3` bits `= (1/2) log_2 N + 2 log_2 log N + O(1)`.
**A single low-height measurement needs poly(log N) bits, not constant
precision.**

Direct inversion (bisection on the unique monotone branch `x in (0,1)`)
at `t = 1/L`; perturbing `R` by `eps`:

| `eps` | `|p_hat - p|` | rounds to `p` |
|---|---|---|
| 1e-2 | 7.0e5 | no |
| 1e-6 | 680.3 | no |
| 1e-8 | 6.82 | no |
| 1e-10 | 0.0682 | yes |
| 1e-12 | 6.8e-4 | yes |

The threshold lies between `1e-8` and `1e-10`, consistent with the
predicted `7.3e-10`.

### 2.2 Dyadic heights and unwrapping

At height `c = 2^k`, a relative error `eps` in `R` gives the angle
`theta_k = 2^k x` with absolute error
`eta_k = eps |cos c - cos theta_k| / |sin theta_k|`.  Wrapping is resolved
by choosing the branch within `pi` of twice the previous *angle*
estimate; the branch is resolvable when `3 eta < pi`, independent of `N`.
The final `x` error is `eta_K / 2^K`.

Observed (`eps = 1e-6`, one-sided worst-case error, `K` doublings,
height `2^K`):

| `K` | height | `|x_hat-x|` | `|p_hat-p|` | exact `p` |
|---|---|---|---|---|
| 2 | 4 | 1.1e-5 | 153.3 | no |
| 4 | 16 | 8.1e-7 | 11.3 | no |
| 6 | 64 | 1.20e-8 | 0.17 | yes |
| 8 | 256 | 4.1e-9 | 0.057 | yes |
| 12 | 4096 | 3.5e-11 | 4.9e-4 | yes |

With `eps = 1e-9`, `K = 2` already recovers `p` exactly.  The height
requirement at constant `eps` is

```
2^K >~ eps * |D_k| * p L / |sin theta_k|  =  Omega(eps p log p),
```

so constant precision needs height `Omega(p)`, exponential in the input
length `log N`.  The general requirement is
`eps <~ |dlogR/dx|/(pL)`: since `|dlogR/dx| ~ c` at generic large `c`,
constant `eps` forces `c >~ eps p L`, while at `c=1` the requirement is
the much smaller `eps <~ 2.2 delta/(p L^2)`.  Low height puts the burden on
precision; constant precision puts it on height.

### 2.3 Off the critical axis

`|dlog D/dx|` and `eps` needed to pin `p` at `s = sigma + i c/L`:

| `sigma` | `c=1` | `c=16` | `c=256` |
|---|---|---|---|
| 0 | 2.04e-2 | 1.23 | 244.9 |
| 0.01 | 2.03e-2 | 1.21 | 227.4 |
| 0.05 | 1.73e-2 | 0.782 | 85.5 |
| 0.1 | 1.08e-2 | 0.271 | 21.2 |
| 0.5 | 2.68e-6 | 8.5e-6 | 3.1e-4 |

(Column entries are `|dlogD/dx|`; the corresponding `eps` to pin `p` is
`|dlogD/dx|/(pL)` and grows as `sigma` increases.)  Moving off the line
does not help: at `sigma = 0.5` the required precision worsens by about
three orders of magnitude, and the Dirichlet series still has abscissa of
convergence `1`, so no off-line evaluation by the series is available.

---

## 3. Mayer transfer operator

### 3.1 Scalar level 1: the extraction mechanism works

Mayer's scalar operator on `H^infty(D)`,

```
(L+ f)(z) = sum_{n>=1} (z+n)^{-2s} f(1/(z+n)),
D = {|z-1| < 3/2},
```

with the explicit Eisenstein period function
`f(zeta) = psi_s^+(zeta+1)`, `psi_s^+(z) = sum^*_{m,n>=0} (mz+n)^{-2s}`
(corner omitted, edges counted `1/2`), satisfies the **inhomogeneous**
equation

```
(1 - L+) f = zeta(2s)/2
```

(not the homogeneous eigenvalue-1 equation; this is the non-cuspidal
source).  Checked at `zeta = 1, 1.3, 1+0.2i`, `s = 2.2`: relative error
`5.0e-6` to `5.9e-6` (series truncation).

The truncated operator on the monomial basis `(z-1)^k`, `k < M`, at
`s = 2.2`, solves `(1-T)a = (zeta(2s)/2) e_0`.  Comparison with the
explicit Taylor coefficients of `psi_s^+(zeta+1)` at `zeta=1`:

| `M` | `max|a_k - a_k(explicit)|` (`k < min(M,8)`) | `min sv(I-T)` |
|---|---|---|
| 8 | 8.70e-5 | 0.7856 |
| 10 | 1.19e-5 | 0.7848 |
| 12 | 4.34e-6 | 0.7846 |
| 16 | 5.64e-6 | 0.7846 |

The truncated resolvent is well conditioned at this `s` (the minimum
singular value of `I-T` is about `0.785`); the truncation is spectrally
accurate for the smooth part of the period function.

Extraction of the coefficient `c_1 = zeta(2s-1)/(2s-1) = 0.3349011105`
(the coefficient of `x^{-1}` in `psi_s^+(x)` at `x -> 0`) from the
**operator coefficients**, using the recursion

```
S(x) = sum_{k>=0} [prod_{j<k} (1+x_j)^{-2s}] f(x_k),
x_j = x/(1+jx),  f(x) = psi_s^+(1+x),
x S(x) -> c_1 :
```

| `x` | `x S(x)` | ratio to `c_1` |
|---|---|---|
| 0.1 | 0.33842140 | 1.0105 |
| 0.05 | 0.33539583 | 1.0015 |
| 0.02 | 0.33435392 | 0.9984 |
| 0.01 | 0.33411875 | 0.9977 |

(Using the explicit series instead of the operator gives ratios
`0.9962` to `1.0089` in the same range.)  So the chain
**truncated resolvent -> period function on the disk -> asymptotic
coefficient** is verified at level 1.

### 3.2 The vector representation

`rho` is the induced permutation representation of `SL_2(Z)` on
`P^1(Z/N)` (right action on lower rows `[c:d]`).  Dimensions:

| `N` | primes | `mu_N` | `prod(r+1)` | `(p+1)(q+1)` |
|---|---|---|---|---|
| 6 | 2,3 | 12 | 12 | 12 |
| 15 | 3,5 | 24 | 24 | 24 |
| 21 | 3,7 | 32 | 32 | 32 |
| 35 | 5,7 | 48 | 48 | 48 |
| 55 | 5,11 | 72 | 72 | 72 |
| 77 | 7,11 | 96 | 96 | 96 |
| 91 | 7,13 | 112 | 112 | 112 |
| 143 | 11,13 | 168 | 168 | 168 |

Group relations checked exactly (`max` entrywise norm `0`):
`S^2 = 1`, `T^N = 1`, `(ST)^3 = 1`, `P^2 = 1` with `P = diag(1,-1)`.

### 3.3 Exact compression measurements

The decisive test is the smallest invariant subspace containing the cusp
vector `e_inf` under the transfer-operator generators
`rho(ST^1), rho(ST^2)`.  Exact span ranks:

| `N` | 6 | 15 | 21 | 35 | 55 | 77 | 91 | 143 |
|---|---|---|---|---|---|---|---|---|
| `mu_N` | 12 | 24 | 32 | 48 | 72 | 96 | 112 | 168 |
| orbit span | 12 | 24 | 32 | 48 | 72 | 96 | 112 | 168 |

It is **full** in every case (the group generated by `ST^1, ST^2`
contains `SL_2(Z)`, and its orbit of `infinity` is all of
`P^1(Z/N)`).  Single-operator Krylov dimensions for
`A = S + T + T^{-1}`: `9` at `N=6`, and `24, 32, 48, 72, 96, 112, 168`
at `N = 15,21,35,55,77,91,143` (full).  The main agent's independent
model gave roughly half of `mu_N` for this operator; the difference is a
representation convention.  Either way there is no `O(log N)` collapse.

### 3.4 Truncated vector operator

Dimension `mu_N M` for one block (the full transfer matrix has two
`L+ / L-` blocks; the script builds one block, optionally multiplied by
the reflection).  At `s = 2.2`:

| `N` | `M` | dim | `min sv(I-L+)` | 2nd |
|---|---|---|---|---|
| 6 | 8 | 96 | 0.766 | 0.793 |
| 6 | 12 | 144 | 0.781 | 0.840 |
| 15 | 8 | 192 | 0.740 | 0.774 |
| 15 | 12 | 288 | 0.767 | 0.778 |
| 21 | 8 | 256 | 0.774 | 0.780 |
| 21 | 12 | 384 | 0.775 | 0.801 |

The truncated operator is well conditioned at this `s`; building it,
however, already costs the `(p+1)(q+1)`-dimensional representation.

### 3.5 The vector Eisenstein extraction: not closed by the naive source

Using the Fraczek--Mayer vector operator `L+` on
`H^infty(D) tensor C[P^1(Z/N)]`, the naive inhomogeneous equation

```
(1 - L+) f = (zeta(2s)/2) e_inf,
```

the conversion `F(x) = P rho(T^{-1}S) P f(x)`, and the
Fraczek--Mayer recursion

```
Psi(x) = rho(T^{-1}) F(x) + (1+x)^{-2s} rho(T'^{-1}) Psi(x/(1+x)),
T' = S T^{-1} S,
```

the identity component at `s = 2.2`, `M = 12`, gives
`B_id = lim x Psi_id(x)`:

| `N` | `x` | `B_id` | expected c1-ratio | `D_N` |
|---|---|---|---|---|
| 6 | 0.05 | -0.005697 | 7.53e-4 | 7.97e-4 |
| 6 | 0.01 | -0.005492 | 7.53e-4 | 7.97e-4 |
| 15 | 0.05 | 0.020382 | 5.1e-5 | 5.4e-5 |
| 15 | 0.01 | 0.017422 | 5.1e-5 | 5.4e-5 |

This does **not** reproduce `D_N`.  The discrepancy is not numerical
noise: it is stable in `x`, and the scalar `N=1` version of the same
pipeline does reproduce its target (Section 3.1).  The missing input is
the correct vector source / cusp projection for the non-cuspidal
Eisenstein solution (the matrix conventions `P rho(T^{-1}S) P`, the
choice of the `+1` shift, and the source vector are not pinned down by
the scalar calibration).  This is a genuine gap in the check, not a
claimed success.

Even if the source were fixed, the operator is `mu_N`-dimensional with
full orbit dimension, so the extraction cannot be done in
`poly(log N)` by this representation.

---

## 4. Public sampling and the Dirichlet-series obstruction

### 4.1 Where `p,q` sit in the series

`sum_{N|c} varphi(c) c^{-2s}`.  The first term `c=N` has coefficient
`varphi(N) = (p-1)(q-1)`; no public formula for this term is available
without the prime factorization `[INFERENCE]`.  The first term whose
*local* `p`-factor appears is `c = N p` (and `N q`);
its relative size to `c=N` is `p^{1-2s}`.  At `s = 1.01`:
`p=3: 0.326`, `p=5: 0.194`, `p=7: 0.137`.  For
`N = 1299712899127` the first such term is at
`c ~ N*min(p,q) = 1.2997e18`, exponential in the input length.

### 4.2 Truncated sums at `Re s > 1` (sieve, `C = 20000`)

| `N` | `s` | rel. error vs closed form | first-term-only error |
|---|---|---|---|
| 15 | 1.01 | 0.850 | 0.972 |
| 15 | 1.1 | 0.199 | 0.764 |
| 15 | 1.5 | 3.73e-4 | 0.302 |
| 21 | 1.1 | 0.212 | 0.761 |
| 35 | 1.1 | 0.232 | 0.745 |
| 77 | 1.1 | 0.269 | 0.738 |

The `delta`-dependent part is `N^{-1/2}`-small relative to the leading
term; exposing the local `p,q` factors needs `C` of order
`N*min(p,q)`, not `poly(log N)`.

### 4.3 At `s = i t` the series does not converge

For `N=15`, `C = 10^2,10^3,10^4,10^5`:

```
|sum_{c<=C} varphi(c) c^{-2 i t}| = 113.0, 1.1739e4, 1.1866e6, 1.1880e8,
```

versus the analytic-continuation modulus `2.0912`.  The partial sums grow
linearly in `C`; no stabilization.  Likewise the scalar transfer sum
`sum_{n<=ncut} |(z+n)^{-2s}|` equals `ncut` exactly at `s = i t`
(10, 100, 1000), while at `s = 2.0` it converges to `0.08232`.

### 4.4 Importance sampling

Proposal `c` uniform on `{N,2N,...,CN}` (`N=15`, `C=20000`), relative
standard deviation of one sample of the term distribution:

| `s` | 1.01 | 1.1 | 1.5 | 2.0 |
|---|---|---|---|---|
| all `c <= C` | 7.59 | 11.65 | 25.88 | 32.50 |
| `c <= 580` | 1.99 | 2.49 | 4.37 | 5.47 |

There is no low-variance estimator: the variance is driven by the large-`c`
tail, which is precisely where the `p,q` dependence lives, and at
`s = i t` the weights have modulus `varphi(c)` with no decay at all.

---

## 5. Findings

**Proved / verified.**

1. The constant-term identity
   `phi_{inf,inf} = sqrt(pi) Gamma(s-1/2)/Gamma(s) sum_{N|c} varphi(c)c^{-2s}`
   and hence
   `D_N(s) = (p-1)(q-1)/((p^{2s}-1)(q^{2s}-1))` (Section 1).
2. At `s = i t` the phase is exactly `exp(-i t L)`, public; only the
   modulus `A/(2|cos(tL)-cos(t delta)|)` carries `p,q`.
3. The precision/height trade-off: at height `c = tL`,
   `Delta x = eps/|dlogR/dx|` with
   `|dlogR/dx| ~ c |sin(cx)|/|cos c - cos(cx)|`.  At `c=1` this needs
   about `(1/2) log_2 N + 2 log_2 log N` bits of relative precision
   (observed: `eps ~ 7.3e-10`, 30.3 bits, at
   `N ~ 1.3e12`); at constant precision it needs height
   `Omega(eps p log p)` (observed: height 64 with `eps=1e-6`, 4096 with
   the same precision for a smaller error).  Off-line `sigma > 0` only
   worsens the conditioning.
4. The vector Mayer operator lives on the induced permutation
   representation of dimension
   `mu_N = prod_{r|N}(r+1) = (p+1)(q+1)`, and the smallest invariant
   subspace containing `e_inf` under `rho(ST^1), rho(ST^2)` is the whole
   space (exact ranks above).  No linear-algebra compression.
5. The scalar transfer-operator chain (truncated resolvent -> period
   function -> asymptotic coefficient) is verified at level 1, including
   the inhomogeneity `(1-L+)f = zeta(2s)/2`.

**Obstruction.**  A `poly(log N)` algorithm from this route must obtain
`D_N(i t)` (or the corresponding period-function coefficient) without
constructing the `mu_N`-dimensional representation and without a
convergent public series at `s = i t`.  The checks identify three
independent walls, any one of which blocks the natural implementations:

* the operator dimension `(p+1)(q+1)` with full cyclic orbit of `e_inf`;
* abscissa of convergence `1` of the Dirichlet series; at `s = i t` the
  terms do not decay (partial sums grow linearly in `C`), and at
  `Re s > 1` the `p,q`-dependent correction is `N^{-1/2}`-small and first
  appears at `c ~ N min(p,q)`;
* importance sampling has variance driven by the large-`c` tail, so no
  low-variance estimator exists at the needed `s`.

The one unclosed piece is the vector Eisenstein extraction: the naive
source `e_inf` and the Fraczek--Mayer matrices do not reproduce `D_N`
(Section 3.5).  Even if that convention is repaired, the dimension and
orbit measurements say the resulting resolvent element is a full
`mu_N`-dimensional object; a genuine opening would have to compute the
local `(r+1)`-dimensional factors without knowing the prime divisors
`r | N`, which is itself the factoring problem.  (`[INFERENCE]` from the
dimension/orbit measurements, not an additional computation.)
