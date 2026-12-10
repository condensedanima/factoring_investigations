# Short-log line sampler

Code: [`checks/short_log_line_sampler.py`](../checks/short_log_line_sampler.py).
Run the finite controls with

```bash
python3 checks/short_log_line_sampler.py --check
```

This note records the exact experiment, the conditional kernel, the envelope
rejection proof and its cost, the finite-precision contract, and the limits of
the implementation.  It is a scratch/implementation note, not a claim.

## Experiment and the nonwrapping promise

Let `A,B >= 1`, `n >= 2`, and let `g,x` be units modulo `n` with `x = g^u`.
The reference state is the equal-amplitude graph of `F(a,b) = g^a x^b`,

    |Psi> = (A B)^(-1/2) sum_{a<A} sum_{b<B} |a> |b> |F(a,b)>,

followed by the ordinary positive-sign QFTs of lengths `A` and `B`
(`|a> -> A^(-1/2) sum_j e_A(j a)|j>`, `e_s(z)=exp(2 pi i z/s)`) and a
computational-basis measurement of all three registers.  Write the outcome as
`(Y,J,K)`.  This is the positive-sign convention of
[`programmable-short-log-quantum-sampler.md`](../claims/programmable-short-log-quantum-sampler.md);
the Ekerå–Håstad paper's `x^{-b}` convention would replace `u` by `-u`.

The sampler is exact only under the **nonwrapping promise**

    g^d != 1 (mod n)     for 0 < |d| <= A-1 + |u| (B-1).

Then two forward pairs produce the same `Y` exactly when
`a' + u b' = a + u b`, and the integer fiber is the only fiber.  A verified
order (or verified lower bound) larger than `nonwrapping_bound(A,B,u)` is a
sufficient certificate.  The routine does not compute or accept the order.
`sample_word` verifies the unit condition and `x = g^u`; it cannot detect a
violated nonwrapping promise.

If wrapping is possible, a work label can have up to two integer lifts and the
correct conditional law is formula (3) of the programmable-sampler claim:
the two interval sums are added **before** squaring.  The line sampler does
not implement that more general law.

## Fiber of a forward witness

Put `c = a + u b`.  A pair `(a',b')` has the same work label iff
`a' = c - u b'` and `0 <= a' < A`, so the allowed `b'` form a single interval.
For the witness itself, `b` is in the interval.

- `u > 0`: `b' in [ceil((c-A+1)/u), floor(c/u)]`.
- `u < 0`, `v=-u`: `b' in [ceil(-c/v), floor((A-1-c)/v)]`.
- `u = 0`: every `b' in [0,B)`.

Intersect with `[0,B-1]`; write the result as `[lo, lo+N)` with `N` its
length.  `fiber_interval(a,b,A,B,u)` returns `(lo, lo+N, N)`.  The witness is
always in the interval because `a'=a` at `b'=b`.

## Conditional law of K

After `Y` is measured, the state is uniform over the fiber.  Conditional on
the Fourier label `J=j`, the positive-sign amplitudes over `K=k` are

    (B N)^(-1/2) sum_{b' in [lo,lo+N)}
        exp(2 pi i (k/B - j u/A) b').

The start `lo` contributes only a unit-modulus phase, so the law depends on
the fiber only through `N`:

    P(K=k | Y, j) = (1/(B N)) | sum_{t=0}^{N-1}
                        exp(2 pi i (k/B - j u/A) t) |^2.

Set

    D = lcm(A,B),   sigma = D/B,   p = j u D/A mod D,
    T_k = k sigma - p,   m_k = min(|T_k|, D-|T_k|).

Since `k/B - j u/A = T_k/D` modulo one,

    s_k = |sum_{t=0}^{N-1} exp(2 pi i T_k t/D)|^2
        = sin^2(pi N m_k / D) / sin^2(pi m_k / D)   (m_k > 0),
    s_k = N^2                                        (m_k = 0),

and `P(K=k | Y,j) = s_k/(B N)`.  Orthogonality of the length-`B` grid gives
the exact identity `sum_{k<B} s_k = B N`; it is used to normalise the
probability utility, not as an assumption of the sampler.

Equivalently, with the Fejér kernel

    F_N(ξ) = (1/N) |sum_{t=0}^{N-1} exp(2 pi i ξ t)|^2,

one has `P(K=k | Y,j) = F_N(k/B - j u/A)/B`.  This is the "shifted Fejér law"
of the claim.  The samples are at the `B` grid points `k/B - j u/A`; the
normalisation `sum_k F_N(...) = B` is the orthogonality identity above.

For the dyadic short-log case `A = M B`, `D=A`, `sigma=M`, so
`T_k = k M - (j u mod A)`; when `A|B`, `D=B` and `sigma=1`.  The code uses the
general `lcm` form and supports any positive `A,B`.

## Rejection envelope

For `m >= 1`, `sin(pi m/D) >= 2m/D` for `m <= D/2`, while the numerator is at
most one, and also `s_k <= N^2`.  Hence

    s_k <= E(m) := min(N^2, D^2/(4 m^2)).

Use the bands `m=0` and `m in [2^l,2^(l+1))` (`l=0,1,...`).  On band `l` the
constant

    E_l = min(N^2, D^2/(4 * 4^l))

dominates every point in the band.  The `B` points `T_k = k sigma - p` are an
arithmetic progression; the count `c_l` of points with `m_k` in a band is
computed exactly by intersecting four integer `t`-intervals (the two signs of
`t` and the two branches of the tent map `m=min(|t|,D-|t|)`) with the
progression `t = -p (mod sigma)` and with `k in [0,B)`.  No loop over `B` is
used.

The proposal draws a band with probability proportional to `c_l E_l`, then a
uniform `k` from the band's point set, then accepts with probability
`s_k/E_l`.  Therefore the accepted `K` is exactly proportional to `s_k`.
All band weights are multiplied by the same power of four to make them
integers; that common scale cancels in the categorical draw and does not
enter the acceptance ratio.

**Constant overhead.**  The points are spaced `sigma = D/B` on the distance
axis.  The number of points at distance at most `d` is at most
`2d/sigma + 2`.  The plateau `E=N^2` extends to `d0 = D/(2N)`, contributing at
most `N^2 (B/N + 2) = BN + 2N^2 <= 3BN`.  The `1/m^2` tail contributes at most
`2BN` by the same shell count.  A dyadic band is at most four times the
pointwise envelope at its nearest distance (the band is `[2^l,2^(l+1))` and
the `1/m^2` factor varies by at most four).  Hence the total envelope is at
most `20 BN`, and the expected number of proposals is at most 20.  The crude
constant is not optimised; the finite controls observe a worst reciprocal
acceptance of 2.883 over the tested plans.

Each proposal costs `O(log D)` band records of `O(log D + log N)` bits and
`O(1)` big-integer operations per selected band, so the bit cost is
logarithmic in the clock sizes and polynomial overall, never linear in `B`.
The plan is memoised for repeated conditional draws (`lru_cache`, 16 entries).

Near-integer centres need no special floating-point case: `m=0` is an exact
integer band, and `m>=1` enters the ordinary sine formula.  If `N=B` and
`p` is divisible by `sigma`, the law is the exact point mass at
`k=p/sigma`; if `p mod sigma` is nearby, the mass sits in the low bands and
is handled by the same envelope.  Two exact cases are short-circuited in the
code rather than sent through rejection: `N=1` gives the uniform law on
`[0,B)`, and the full-fiber integer-centre case above returns `p/sigma`.
All other singleton/partial/full-fiber and near-integer cases use the
envelope.  The small-clock checks include exact, half-integer, near-integer
and wrapped centres.

## Public API

```python
sample_word(n, g, x, A, B, u, rng, *, eps=Fraction(1, 1<<45)) -> (y, j, k)
sample_k(a, b, A, B, u, j, rng, *, eps=Fraction(1, 1<<45)) -> k
fiber_interval(a, b, A, B, u) -> (lo, lo+N, N)
nonwrapping_bound(A, B, u) -> A-1 + |u|(B-1)
k_probability(k, A, B, u, j, N, *, dps=50) -> float
k_probabilities(A, B, u, j, N, *, dps=50) -> list[float]
```

`sample_word` checks that `g` is a unit, verifies `x = g^u`, draws `(a,b)`
uniformly, computes the actual `Y = g^a x^b`, draws `J` uniformly, and draws
`K` with `sample_k`.  Negative `u` and `u=0` are supported; negative `u`
requires `g` invertible modulo `n` (which the unit check ensures).

`sample_k` is the compiler-facing primitive requested for the fixed-prime
per-shot path.  It takes one forward witness `(a,b)` for `Y` and a chosen
`J=j`, uses only the witness's fiber length `N`, and never resamples the
forward pair.  It therefore retains the same `Y` and fiber after a
conditional split.  It does not need `n,g,x` or any order.

The probability utilities are for tests.  They return binary64 values.
`dps` controls the internal mpmath evaluation precision; it cannot improve
the final double rounding.  The TV error of a returned list is at most
`B * 2^-53` plus the internal evaluation slack, so it is suitable for small
`B` and TV comparisons at roughly `1e-12` and above.  The closed form is
evaluated directly; the exact normalisation `B*N` is used rather than a
numerical sum.

## Finite precision and eps

`(Y,J)` are always exact.  The band choice and the uniform choice of `k`
inside a band are exact integer operations.  Only the acceptance probability
is floating point.

- For `eps >= 2^-45` and `D.bit_length(), N.bit_length() <= 900`, the binary64
  path is used.  Sines are evaluated after reducing the argument to
  `[0, pi/2]` (the complement `D-t` is used when `2t>D`), and the acceptance
  ratio is formed from the exact quantities `N`, `m`, `D`, the exact band
  branch and, where cancellation is possible, integer quotients before
  division.  The per-draw variation distance from the exact law is below
  `2^-46`; the check threshold `2^-45` has a factor of safety.
- Otherwise an mpmath evaluation is used with
  `max(80, bit_length(denominator(eps)) + 40)` bits.  The acceptance threshold
  uses `getrandbits(prec+16)`, so the acceptance resolution is `2^-prec`, and
  `2^-prec < 2^-40 * eps`.  The mpmath block is guarded by a module lock and
  wrapped in `mp.workprec`; importing the module does not touch mpmath, and
  each mpmath call restores the previous precision.
- The strict path requires the RNG to provide `getrandbits` in addition to
  `randrange` and `random`.  `random.Random` does.

The `eps` argument is therefore a conservative target for the TV error of the
whole word; the actual binary64 path is typically far below it.

## Finite controls

`--check` runs on CPython 3.14.8 (standard library plus mpmath) and takes
about 40 seconds.  The sections are:

1. `fiber_interval` against direct enumeration, including `u=0`, negative
   slopes, `|u|>A`, `A<B`, `A=B`, non-dyadic `A,B`, and singleton/full fibers.
2. The closed-form conditional law against a direct complex geometric sum,
   and the full explicit positive-sign QFT joint against
   `N/(AB) * 1/A * k_probability(...)` on `n=101, g=2` nonwrapping boxes
   (`A,B in {(8,4),(6,10)}`, `u in {3,-2,-13}`; the script also checks the
   sufficient order bound).
3. The envelope plan against brute-force band counts, pointwise domination
   `s_k <= E_l`, and the constant-overhead bound.  Observed worst reciprocal
   acceptance over the tested plans: 2.883.
4. Conditional TV of `sample_k` against the exact law on hostile boxes:
   singleton, partial and full fibers; `u=0`; negative slopes; exact,
   half-integer, near-integer and wrapped frequency centres; a `2^10` clock
   with `B=4`.  Worst TV in the run: 0.01878 at 20000 draws per cell.
5. Whole-word TV of `sample_word` against the explicit QFT joint on two small
   nonwrapping boxes.
6. Huge `A=2^300`, `B=8`: actual `sample_k` draws against direct fiber
   amplitudes (mpmath, 120 bits); `sample_word` smoke draws.
7. Huge `B=2^300`: `N=1` uniformity over residues mod 64, exact-centre point
   mass; `B=2^200` with full fiber and a half-integer centre (local
   probabilities at `k=0,1,2,3,B/2,B-1` against the closed form); a
   near-integer centre with `sigma=2^200` where the mass at `k=0` is
   `1-O(2^-400)`.
8. Strict `eps=2^-80` path on a small case, including a check that `mp.dps`
   is unchanged after the call.
9. A `2^400`-clock draw smoke test, which would be impossible by register
   enumeration.

These are finite checks, not proofs of the asymptotic statements.  The
envelope argument above is the proof; the checks exercise its implementation.

## Caveats

- The nonwrapping promise is external.  `sample_word` checks `g` is a unit and
  `x=g^u`, but it cannot check the order.  A violated promise can produce the
  correct forward `Y` yet the wrong conditional `K` law.
- A non-unit `g` is rejected by `sample_word`; powers of non-units do not have
  the group-line fiber used here.
- `sample_k` accepts any witness in `[0,A) x [0,B)`, because every such pair is
  in its own integer fiber.  It does not know or check which `Y` the caller has
  in mind; the caller must pass a witness for the intended forward value.
- The implementation supports arbitrary positive `A,B` through `lcm(A,B)`; it
  does not require powers of two.  Efficient implementation of an arbitrary
  length QFT is a separate quantum-circuit matter and is not addressed by
  this classical law sampler.
- The mpmath path is serialised by a lock.  It is intended for strict `eps`
  or >900-bit clocks; the binary64 path is used for the usual short-log
  parameter sizes.
