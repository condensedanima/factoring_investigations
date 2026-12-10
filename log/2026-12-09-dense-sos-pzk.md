# Tiny dense mixed-witness SoS diagnostic (PZK square-coset core)

**Date:** 2026-12-09. **Script:** `checks/dense_sos_pzk.py`.
**Environment:** Python 3.14, numpy 2.5.4, scipy 1.18.1, cvxopt 1.3.3
(`cvxopt.solvers.sdp`), 8-core Linux host.  Default run:
`python3 checks/dense_sos_pzk.py --workers 6` (72.3 s wall; a repeat
run gave 73.5 s).  Extended runs:
`--deep` adds the C1 large-`N` scan and the `N=21` dense two-witness cases.

All numbers below are the exact output of the script; finite checks, not
proofs.  The SDP data are rational and the solver tolerances are
`abstol=reltol=feastol=1e-8`; "certificate verified" means the returned dual
matrix `Z` is PSD and the normalised stationarity residual is below `1e-9`
unless a different value is quoted.

---

## 1. Solver architecture and validation

A Boolean Lasserre/SoS feasibility solver was written directly against
`cvxopt.solvers.sdp`.

* Moment variables are `y_S = E[prod_{i in S} x_i]` for squarefree `S`,
  `|S| <= 2d`; `y_empty = 1` is eliminated and the Boolean relations
  `x_i^2 = x_i` are imposed by reducing every monomial to its support.
* `d=1` is degree 2, `d=2` degree 4, `d=3` degree 6.
* The moment matrix `M_d(y)` has rows indexed by monomials of degree `<= d`
  and entries `M_d[u,v] = y_{u union v}`; it is constrained PSD.
* An equality `g = 0` of degree 2 is imposed by the localiser
  `M_{d-1}(g y) = 0`, equivalently `E[g m_w] = 0` for every monomial `w`
  with `|w| <= 2d-2`.
* A linear inequality `h >= 0` is imposed by `M_{d-1}(h y) >= 0`.
* Equality rows are normalised to entries `O(1)`, dependent rows are removed
  by a rank-revealing QR, and the retained equalities are passed explicitly
  to cvxopt as `A y = b`.
* `ldl2` is used first; on `unknown` or a cvxopt zero-scaling exception the
  script retries with `qr` (the `solver_note` column records this).
* Every accepted point is checked to satisfy the equalities and every PSD
  block.  Every `primal infeasible` answer is checked against the returned
  dual certificate: `Z_k >= 0`, `A'y - sum_k <A_{k,t}, Z_k> = 0` for every
  moment coordinate, and `-sum_k <h_k, Z_k> - b'y > 0`.
* Ground truth is obtained by exhaustive integer search for the small
  instances: `sqrt_table`, `factor_pairs`, `sqrt1_nontrivial`,
  `two_witness_unsigned/signed`.

Validation output (`--skip A,B,C1,C2,C3`):

```
val_x1+x2=1_d1         optimal          it=5 eqres=2.22e-16
val_x1+x2=1_d2         optimal          it=5 eqres=4.44e-16
val_x1+x2=3_d1         primal infeasible certres=1.35e-10
val_x1+x2=3_d2         infeasible (equalities)
val_x1x2=1_d1          optimal          mineig=1.00e-10
val_x1x2=1,x1+x2=1_d1  primal infeasible certres=9.82e-11
val_xor_feasible_d1    optimal
val_xor_cycle_infeasible_d1 primal infeasible certres=5.79e-12
```

The feasible/infeasible controls, the unique-solution quadratic, and the
inconsistent XOR cycle are all decided with residuals around `1e-10` or
better, so the primal/dual plumbing is not the source of the later answers.
A linear-equality inconsistency is reported separately as
`infeasible (equalities)` (the moment equations have no solution at all;
no PSD certificate is needed).

---

## 2. Experiment A: dense single-witness `x^2 - kN = mu`

Variables: `n = bit_length(N)` bits of `x` and `n` bits of `k`, so
`x,k in [0, 2^n-1]`; inequalities `x <= N-1`, `k <= N-2`.
`mu` runs over one representative of each of the four local-sign classes
`(Legendre(mu,p), Legendre(mu,q)) in {+-1}^2`.  A class is a true square
exactly for `(+,+)`; `(-,-)` is the hard Jacobi `+1` nonsquare;
`(+,-)` and `(-,+)` have Jacobi `-1`.

### 2.1 `d=1` (degree 2) and `d=2` (degree 4)

Every instance for `N = 15,21,35,55` at `d=1,2` (and `N=77` at `d=1`)
returned `optimal`.  **No nonsquare class, including the hard `(-,-)`
class, and no Jacobi `-1` class was refuted at degree 4.**  The `d=2`
instances are not borderline: gaps are `1e-10`--`9e-9`, primal/dual
infeasibilities are `1e-9` or smaller, and the moment matrices have rank
one below the basis size (`36/37`, `55/56`, `78/79`), not a low-rank face.

Hard `(-,-)` pseudoexpectations at `d=2`:

| `N` | `mu` | `E[x]` | `E[k]` | `Var(x)=E[x^2]-E[x]^2` | rank `M_2` | min eig `M_2` |
|---|---|---|---|---|---|---|
| 15 | 2 | 6.603 | 3.923 | 17.240 | 36 of 37 | 1.38e-10 |
| 21 | 5 | 10.321 | 6.834 | 41.984 | 55 of 56 | 4.29e-11 |
| 35 | 3 | 18.317 | 14.049 | 159.212 | 78 of 79 | 5.44e-10 |
| 55 | 2 | 21.995 | 14.152 | 296.552 | 78 of 79 | 2.19e-10 |

The true square `(+,+)` is not a delta either; e.g. `N=15, mu=1` at `d=2`
has `E[x]=6.204`, `E[k]=3.740`, `Var(x)=18.607`, `rank M_2 = 36`.  The
Jacobi `-1` controls behave identically (`N=15, mu=7`: `E[x]=7.570`,
`E[k]=4.279`, `Var=13.885`; `N=15, mu=11`: `E[x]=7.918`, `E[k]=4.310`).

The equality `E[x^2] = N E[k] + mu` holds by construction (`E[g]=0`), but
`E[x]^2 != E[x^2]`: the pseudoexpectation is an interior moment matrix with
fractional bit means, not a low-rank boundary artifact and not a delta at a
real non-integer root.  (A real root's binary digits do not satisfy the
Boolean equation; see Section 5.)

### 2.2 `d=3` (degree 6) on the tiny instance `N=15`

All three nonsquare classes are refuted:

| class | `mu` | status | certificate value | rel. stationarity | min eig `Z` |
|---|---|---|---|---|---|
| `(-,-)` | 2 | primal infeasible | 1.0000 | 4.30e-13 | 0.14, 0.41, 0.37 |
| `(-,+)` | 11 | primal infeasible | 1.0000 | 1.54e-12 | 0.08, 0.39, 0.28 |
| `(+,-)` | 7 | primal infeasible | 1.0000 | 3.62e-13 | 0.31, 0.37, 0.30 |

Thus degree 6 **does** distinguish `(-,-)` from `(+,+)` at `N=15`, and it
also refutes both Jacobi `-1` classes.  The `(+,+)` instance is feasible by
an explicit Boolean delta moment (`eqres = 0`, block eigenvalues `0` to
`1e-16`): the `d=3` equalities imply `E[g^2] = 0`, hence `g` is in the
kernel of `M_3`, so the moment matrix is singular and no strictly feasible
SDP point exists.  cvxopt's barrier method therefore struggles on feasible
`d=3` instances; the explicit delta is the reliable feasibility certificate.

### 2.3 Boundary controls for the degree-6 refutations

* **No box inequalities at all** (`x,k` allowed the full `n`-bit range),
  `N=15`, `d=3`: `mu=7` and `mu=8` are still `primal infeasible`, with
  certificate value `1.0000` and relative stationarity `1.35e-13` /
  `1.11e-13`.  The refutation is not produced by `x<=N-1` or `k<=N-2`.
* **Prime control** `N=13`, `mu=2` (nonsquare mod 13), `d=3`:
  `primal infeasible`, certificate value `1.0000`, relative stationarity
  `2.30e-14`.  Here `2^n-1 = 15 > 13`, so the refutation is not the
  special `N = 2^n-1` coincidence either.
* A `d=3` feasible instance without boxes (`mu=1`) is `unknown` after 100
  iterations with large residuals — the forced-kernel boundary again, not
  an infeasibility signal.

**Answer to the Experiment A key question:** degree 4 does *not* distinguish
`(-,-)` from `(+,+)` and does *not* refute either Jacobi `-1` class.  Degree
6 does refute all three nonsquare classes on `N=15`, with certificates that
survive removal of the range inequalities and a prime control at `N=13`.

---

## 3. Experiment B: two-witness collision, sparse vs dense

The dense unsigned instance uses `w,u,k` each `n` bits and
`w^2 - mu u^2 - k N = 0`, `k >= 0`, plus `1 <= u <= N-1`, `w <= N-1`.
The sparse instance shares `z`:
`z = w^2 mod N` and `z = mu u^2 mod N`, with two PSD blocks on
`(w,k1,z)` and `(u,k2,z)`; the complete encoding needs `n` bits for `k1`
and **`2n` bits for `k2`** (since `k2 = (mu u^2 - z)/N < N^2`).
Signed `k` makes the Jacobi `-1` classes integer-solvable through a
non-unit `u`; only the hard `(-,-)` class stays unsolvable.

Exact integer solvability (brute force over `1 <= w,u <= N-1`):

| `N` | class | `mu` | unsigned `k>=0` solutions | signed solutions |
|---|---|---|---|---|
| 15 | `(+,+)` | 1 | 29 | 44 |
| 15 | `(-,-)` | 2 | **0** | **0** |
| 15 | `(+,-)` | 7 | **0** | 4 |
| 15 | `(-,+)` | 11 | 1 | 8 |
| 21 | `(+,+)` | 1 | 42 | 64 |
| 21 | `(-,-)` | 5 | **0** | **0** |
| 21 | `(+,-)` | 10 | **0** | 4 |
| 21 | `(-,+)` | 2 | 4 | 12 |
| 35 | `(+,+)` | 1 | 75 | 116 |
| 35 | `(-,-)` | 3 | **0** | **0** |
| 35 | `(+,-)` | 6 | 1 | 8 |
| 35 | `(-,+)` | 2 | 4 | 12 |

The unsigned inequality `k>=0` breaks the symmetry between the two Jacobi
`-1` classes: `(+,-)` has only negative-`k` non-unit witnesses in these
instances, while `(-,+)` has non-negative ones.  The signed and sparse
formulations accept both Jacobi `-1` classes via a non-unit `u`; the hard
`(-,-)` class remains unsolvable in every formulation.

### 3.1 Results

Dense unsigned, `N=15`, `d=1,2` (all four classes): every status is
`optimal`.  This includes the two **integer-unsolvable** classes:

* `(-,-)`, `mu=2`, `d=2`: `E[w]=7.661`, `E[u]=3.322`, `E[k]=2.648`,
  min eig moment matrix `4.6e-11`.
* `(+,-)`, `mu=7`, `d=2`: `E[w]=8.785`, `E[u]=2.299`, `E[k]=2.812`,
  min eig moment matrix `2.49e-12`.
* `(+,+)`, `mu=1`, `d=2`: `E[w]=6.879`, `E[u]=3.598`, `E[k]=2.749`.
* `(-,+)`, `mu=11`, `d=2`: `optimal`; this class has the genuine
  unsigned witness `(w,u,k)=(12,3,3)`, and its explicit delta moment is
  PSD.

Sparse `z`-sharing, `N=15`, `d=1`: every class is `optimal`, including the
integer-unsolvable `(-,-)` (`E[w]=2.051`, `E[u]=1.623`, `E[z]=1.744`).
The sparse `(+,-)` and `(-,+)` classes have explicit integer witnesses and
their sparse delta moments are PSD; the sparse `(-,-)` does not.

Signed dense equations make the loophole explicit.  `--deep` verifies the
following signed witnesses (explicit PSD delta moments, `eqres <= 2.6e-16`):

| `N` | `(+,+)` | `(-,-)` | `(+,-)` | `(-,+)` |
|---|---|---|---|---|
| 15 | `k=0` | **unsolvable** | `k=-10` | `k=-6` |
| 21 | `k=0` | **unsolvable** | `k=-21` | `k=3` |
| 35 | `k=0` | **unsolvable** | `k=-7` | `k=5` |

Exactly the hard `(-,-)` class has no signed or sparse witness.

Dense `d=1` for `N=21,35`: every class is `optimal`, including the
integer-unsolvable `(-,-)` (`N=21, mu=5`: `optimal`, gap `1.5e-9`;
`N=35, mu=3`: `optimal`, gap `1.2e-9`) and `(+,-)` (`N=21, mu=10` and
`N=35, mu=6`: `optimal`).  The same holds for sparse `d=1` at `N=21,35`.

The dense `N=21` `d=2` cases were run with `--deep`
(`python3 checks/dense_sos_pzk.py --deep --skip val,A,C1,C2,C3 --workers 6`;
`[B] 32 SDP tasks in 116.1 s (wall)`, total `178.7 s`).  All four local
classes are accepted:

| class | `mu` | status | it | gap | `E[w]` | `E[u]` | `E[k]` |
|---|---|---|---|---|---|---|---|
| `(+,+)` | 1 | optimal | 9 | 1.78e-9 | 11.895 | 5.957 | 5.490 |
| `(-,-)` | 5 | optimal | 12 | 1.09e-9 | 13.111 | 3.532 | 5.251 |
| `(+,-)` | 10 | optimal | 14 | 7.19e-10 | 13.436 | 2.541 | 5.836 |
| `(-,+)` | 2 | optimal | 12 | 3.21e-10 | 11.478 | 3.898 | 5.658 |

The `(-,-)` and `(+,-)` instances have **no** unsigned integer witness, so
both are false accepts at degree 4.  `N=35` dense `d=2` (18 variables,
moment matrix of order 172) and the sparse `d=2` instance (complete
`2n`-bit `k2`, `B`-clique of `4n` variables and a `137 x 137` block
already at `N=15`) exceed the present time budget and are not run; the
script states these size caps explicitly.

**Experiment B conclusion.** Low-degree dense and sparse SoS both accept the
hard `(-,-)` two-witness instance, whose integer solution set is empty, via
fractional continuous pseudoexpectations.  The unsigned dense equation
additionally rejects one Jacobi `-1` class by the sign constraint `k>=0`;
this is an artifact of the inequality, not a squareness test, because the
signed equation has genuine non-unit witnesses for that class and only
`(-,-)` remains unsolvable.  No low-degree mixed-witness SoS distinguishes
the PZK hard case from a true square.

---

## 4. Experiment C: direct factoring equations

### 4.1 C1: carry-free `a b = N`, `a,b` odd, `2 <= a <= b <= N-1`

`d=1` (degree 2): every prime and composite tested is `optimal`; primes are
falsely accepted.  Example: `N=11` gives `E[a]=3.000`, `E[b]=3.667`;
`N=31` gives `E[a]=4.108`, `E[b]=6.583`.

`d=2` (degree 4), default set:

| `N` | type | status | certificate | `E[a]` | `E[b]` |
|---|---|---|---|---|---|
| 11 | prime | primal infeasible | 1.00, res 4.9e-10 | — | — |
| 13 | prime | primal infeasible | 1.00, res 1.7e-10 | — | — |
| 17 | prime | primal infeasible | 1.00, res 1.4e-11 | — | — |
| 19 | prime | primal infeasible | 1.00, res 4.6e-13 | — | — |
| 23 | prime | primal infeasible | 1.00, res 3.2e-11 | — | — |
| 29 | prime | primal infeasible | 1.00, res 1.7e-12 | — | — |
| 31 | prime | primal infeasible | 1.00, res 7.4e-12 | — | — |
| 15 | 3x5 | optimal | — | 3.000 | 5.000 |
| 21 | 3x7 | optimal | — | 3.000 | 7.000 |
| 25 | 5x5 | optimal | — | 5.000 | 5.000 |
| 35 | 5x7 | optimal | — | 5.000 | 7.000 |

The composite explicit factor delta moments have equality residual
`1.6e-16` or less and all block eigenvalues in `[-7e-16, 0]`.  So at
degree 4 the tiny C1 system is a perfect primality test on
`11..31 vs 15,21,25,35` and recovers the exact factor pair on the
composites.

`d=3`: `N=11,13` are `infeasible (equalities)` (the linearised moment
equations are inconsistent); `N=15` is `optimal` (and the explicit factor
delta is PSD).

**Extended `--deep` scan.** The same `d=2` test was run on primes
`37..199` and composites `55..323`:

* Primes `37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167`
  are all `primal infeasible` with certificate value `1.00`.
* Primes `173,179,181,191,197,199` are `optimal` (false accepts) with
  fractional `E[a],E[b]`, e.g. `N=173: E[a]=7.587, E[b]=27.424`;
  `N=181: 8.048, 27.192`.  `N=193` is `unknown`.
* Composites `55,65,77,85,95,119,121` are `optimal` with `E[a],E[b]`
  equal to the exact factor pair (`5,11`; `5,13`; `7,11`; `5,17`;
  `5,19`; `7,17`; `11,11`).
* Composites `187,221,247,299,323` are `optimal` but with fractional
  `E[a],E[b]` not equal to the factors (`N=187: 8.346,27.294`;
  `N=221: 9.503,29.860`); `N=91` is `unknown`; `N=143` hits a cvxopt
  zero-scaling error in both `ldl2` and `qr` (a numerical failure, not a
  refutation).

Thus the degree-4 frontier is sharp: primes are refuted up to `167` and
falsely accepted from `173` onward.  Both `167` and `173` are 8-bit
numbers, so the transition is **not** the `N < 2^n` boundary; it is a
genuine collapse of the degree-4 relaxation.  Factor recovery is reliable
only up to about `N=121`; beyond that the accepted pseudoexpectation is
continuous and fractional even when `N` is composite.

### 4.2 C2: bit-by-bit carry chain

Variables: free odd `a` bits, free `b` bits, and small carry bits
(`c_i < 2^m`, `m = bit_length(na+1)`), with the column equations
`sum_j a_j b_{i-j} + c_i = s_i + 2 c_{i+1}`, `s_i` the bits of `N`,
`c_0 = c_{top} = 0`.

* `d=1`: `N=13,15,17,21` all `optimal`; primes `13,17` are falsely
  accepted with fractional `E[a],E[b]`.
* `d=2`: `N=13` (prime) is `infeasible (equalities)`; `N=15` is
  `optimal` with `E[a]=3.000`, `E[b]=5.000` and equality residual `0`,
  block eigenvalues in `[-6e-16, 0]`.  The explicit carry-chain delta
  for `N=15` has equality residual `0` and PSD blocks.
* `N=17,21` at `d=2` have 15 variables and `ny = 1940`; the default run
  skips them by size, so no `d=2` SDP status is claimed for them.  The
  factor pair is known, hence the true integer instance is feasible, but
  the SDP was not completed within the time budget.

The carry-chain encoding is sound (the telescoping product identity
recovers `ab=N` for any integer carries) but its `d=2` moment matrix is
too large for the present budget beyond `N=15`.

### 4.3 C3: nontrivial square root of 1, `x^2 - 1 = kN`, `2 <= x <= N-2`

* `d=1` and `d=2`: **every** instance is `optimal`, including all primes
  `11..31` and the composite prime power `N=25`, which has no nontrivial
  square root of 1.  Examples at `d=2`:
  `N=11: E[x]=5.451, E[k]=3.066`; `N=25: E[x]=10.044, E[k]=6.148`;
  `N=15: E[x]=6.433, E[k]=3.641`.  The moment matrices are interior
  (min eigenvalue `4e-11` to `3e-9`), so these are genuine false accepts,
  not boundary noise.
* `d=3`: `N=11,13` are `primal infeasible` with certificate value `1.00`
  and relative stationarity `2.59e-12` / `5.16e-13`; `N=15` is feasible
  by the explicit root delta (`x=4,k=1`, `eqres=1.7e-18`, PSD blocks);
  the SDP is skipped because the equalities force the moment matrix
  kernel.
* Explicit root delta moments for `N=15,21,35` are PSD
  (`eqres <= 1.7e-17`).

C3 is strictly weaker than C1: at degree 4 it does not even refute primes;
only at degree 6 do the tiny `N=11,13` primes get refuted.

---

## 5. Structural interpretation

1. **False accepts are interior continuous pseudoexpectations, not
   low-rank or box artifacts.**  At `d=2` the moment matrices have rank
   one below the basis size (`36/37`, `55/56`, `78/79` in Experiment A;
   similarly in B and C3), strictly positive minimum eigenvalues, and
   fractional bit means.  The equality `E[g]=0` is met by a nontrivial covariance, e.g.
   `E[x^2] = N E[k] + mu` and `Var(x) > 0`.  A real non-integer root does
   not explain this: the Boolean digits of a real point evaluate to a
   *different* integer point, so a real-root delta does not satisfy the
   equation.  The pseudoexpectation is genuinely non-classical.
2. **The `d=3` feasible side is a forced-kernel boundary.**  For a single
   quadratic equality `g=0`, the localiser `M_2(g y)=0` at `d=3` implies
   `E[g q]=0` for every polynomial `q` of degree `<=4`, in particular
   `E[g^2]=0`.  Since `g` is a degree-2 vector in the moment-matrix basis,
   `M_3 g = 0`: the moment matrix is singular at every feasible point.
   cvxopt's barrier method can return `unknown` or fail on such faces.  The
   explicit Boolean delta moments are the correct feasibility certificate;
   infeasibility on the same instances is certified by dual PSD matrices.
3. **The degree-6 refutations use the arithmetic, not the boxes.**  Removing
   all range inequalities leaves the `N=15, mu=7,8` refutations intact, and
   a prime control `N=13, mu=2` (with `2^n-1 > N`) is also refuted.  The
   certificates have value `1` and relative stationarity `1e-14`--`1e-12`.
4. **The mixed-witness loophole.**  The sparse and signed two-witness
   systems are satisfied by a non-unit `u` sharing one prime factor with
   `N`; this makes both Jacobi `-1` classes genuinely solvable and only
   `(-,-)` unsolvable.  The unsigned dense equation with `k>=0` rejects
   one Jacobi `-1` class only because its non-unit witness has negative
   `k`.  Therefore the unsigned `k>=0` inequality is not a sound
   square-coset test; the sparse/signed versions expose the intended
   collision but are also false-accepted at low SoS degree for the hard
   `(-,-)` class.
5. **The C1 degree-4 frontier is real but finite-size.**  The carry-free
   `ab=N` SoS refutes primes through `167` and false-accepts from `173`,
   within the same bit length, and it recovers factors only through about
   `121`.  This is a finite-size strength/conditioning collapse of the
   degree-4 relaxation, not a trivial `N < 2^n` artifact.  It also shows
   that a low-degree SoS can be a surprisingly strong compositeness test on
   tiny inputs without yielding a scalable factoring algorithm: the degree
   needed for a refutation is expected to grow, and the SDP data are
   numerically fragile at the frontier (`N=91` unknown, `N=143` solver
   error).
6. **Solver duality is checked, not assumed.**  Accepted points satisfy
   `A y = b` to `1e-13` and all blocks are PSD to `1e-8`; infeasibility
   certificates satisfy `Z >= 0`, the stationarity identity to
   `1e-13`--`1e-12` relative, and a positive certificate value.  The
   remaining numerical failures (`unknown`, zero-scaling exceptions) are
   reported explicitly and are not counted as decisions.

---

## 6. Scope and limitations

* All arithmetic is over the small instances `N <= 323`; ground truth is
  exhaustive integer search, not a general theorem.
* `d=3` is used only where cvxopt converges cleanly (refutations and the
  tiny `N=11,13` C3 cases) or where an explicit delta moment settles
  feasibility.  Feasible `d=3` SDPs are on a forced-kernel boundary and are
  not reliable with cvxopt's barrier method.
* Dense two-witness `N=35` at `d=2` and sparse two-witness `d=2` exceed
  the default time budget; the script documents the size caps.  The `N=21`
  `d=2` cases are run under `--deep` (all four accepted; the `(-,-)` and
  `(+,-)` classes are false accepts).
* Finite checks are not proofs.  The experiments rule out low-degree
  dense/sparse SoS as a *sound* PZK square-coset decision procedure on the
  tested instances; they do not prove an asymptotic lower bound.
