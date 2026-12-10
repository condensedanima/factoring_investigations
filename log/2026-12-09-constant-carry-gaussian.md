# Constant-carry cyclic Gaussian circuits: the sharp factor-bias bound, and what mixed modulus does and does not change

**Main-agent corrections at close.** The 56 finite checks in `checks/constant_carry_gaussian.py` all passed (independently rerun). Do **not** rely on three misstatements in the original writeup below:

1. **$\tau(N)$ is public (fixes §2.1 caveat).** For every odd $N$, Gauss's theorem gives $\tau(N)=\sum_{x\bmod N}e_N(x^2)=\varepsilon_N\sqrt N$ with $\varepsilon_N=1$ if $N\equiv1\bmod4$ and $\varepsilon_N=i$ if $N\equiv3\bmod4$. No unknown per-$N$ phase exists (verified to $7.2\times10^{-17}$ in closed-form branch evaluations at $N=77$).
2. **BPP simulation *does* follow by Monte Carlo importance sampling—Section 5 only refutes deterministic truncation.** Truncating the harmonic sum deterministically indeed needs $\Theta(N^k)$ terms (Theorem 3). However, because $|c(h)|=1/(N\sin(\pi h/(2N)))$ is monotone on $[1,N]$ and bounded on each of the $O(\log N)$ dyadic blocks $[2^j,2^{j+1})$ by its left endpoint, drawing $\mathbf h$ from the exact dyadic envelope ($Z_{\rm env}=O(\log N)$, zero exact $\|c\|_1$ computation and zero truncation) yields an unbiased estimator of any amplitude or probability $\langle\psi_0|U^\dagger OU|\psi_0\rangle$ with bounded magnitude $O((C\log N)^{2k})$. By Hoeffding's inequality, $O((C\log N)^{4k}\epsilon^{-2}\log(1/\delta))$ samples give an unconditional **simulate-or-factor dichotomy in BPP**: either a sampled branch is exposing (yielding a proper factor via $\gcd$) or every sampled branch is closed/degenerate and evaluates in polynomial time to additive error $\epsilon$ (including bit-by-bit interval marginals, since any interval indicator also has $\ell^1$-norm $O(\log N)$).
3. **Lemma 5 / Theorem 2 miss the $j=0$ root term $1/h_0$ for general polynomial determinants $\Delta(h)$.** For $\Delta(h)=h$, the smallest root is $h_0=p$, so the $O(\log N/\min(p,q))$ bound is exact. For a general chirp determinant $\Delta(h)=ah+b$ or quadratic $\Delta(h)$, a congruence $p\mid\Delta(h_0)$ can have $h_0=O(1)$, contributing $1/h_0=O(1)$ (explaining why the chirp exposing $\ell^1$-weight in §2.5 grew $0.57\to0.73\to0.98\to1.10$ from $N=15$ to $55$). The sharp unconditional statement is the **simulate-or-factor dichotomy**: any circuit whose exposing $\ell^1$-weight exceeds $\delta$ is factored with probability $\Omega(\delta/(C\log N)^k)$ by drawing a single tuple from the dyadic envelope.
Approach 3 of the current round. Script: [`checks/constant_carry_gaussian.py`](../checks/constant_carry_gaussian.py).
Run: `python3 checks/constant_carry_gaussian.py` — **56 checks, 0 failures**, wall time 132 s,
Python 3.14 + numpy 2.5.4 (single dependency). Everything below that is labelled *checked* is an
exact finite computation (complex128, 1e-9 tolerances); everything labelled *proved* has a proof
in this note. Finite checks are not proofs.

## 0. Model

$N=pq$ odd, $M=2N$, $p<q$. A **$k$-carry cyclic Gaussian circuit** on $r$ registers over
$\mathbb Z/M$ is a sequence of gates from

* $\mathrm{QFT}_M$ on any register;
* diagonal quadratic phases $|x\rangle\mapsto e_M(x^TQx+b^Tx)|x\rangle$, $Q$ symmetric;
* affine permutations $|x\rangle\mapsto|Ax+v\rangle$, $A$ invertible mod $M$;
* $k$ **carry gates**, each a diagonal gate whose symbol has the $\ell^1$ expansion
  $\sum_h c(h)e_M(h f(x))$ with $f$ bilinear (or a threshold/interval function of a bilinear $f$);
* measurement in the computational or Fourier basis.

Initial state: uniform over $(\mathbb Z/M)^r$ (all statements below are linear in the initial
state, so cosets behave the same). The carry gate $S_N$ is the quotient-parity gate
$|x,y\rangle\mapsto(-1)^{\lfloor xy/N\rfloor}|x,y\rangle$.

**Branch expansion.** Replacing each carry gate by its expansion, a $k$-carry circuit becomes a
weighted sum of $|\mathcal H|^k$ *pure Gaussian branches* $A_{\mathbf h}$, $\mathbf h=(h_1,\dots,h_k)$,
with weights $\prod_j c(h_j)$.

Throughout, *bad* / *exposing* means the branch contains a proper factor of $N$ in a publicly
checkable way; the precise classification is in §3.

---

## 1. Exact Fourier decomposition of the carry gate (proved)

**Lemma 1.** On $\mathbb Z/2N$,
$$(-1)^{\lfloor t/N\rfloor}=\sum_{h\ \mathrm{odd}} c(h)\,e_{2N}(ht),\qquad
c(h)=\frac{2}{N\,(1-e_{2N}(-h))},$$
and
$$\|c\|_1 \;=\; \frac{2}{\pi}\ln(2N)+\frac{2}{\pi}\Big(\gamma+\ln\frac{4}{\pi}\Big)+o(1).$$

*Proof.* Let $f(t)=(-1)^{\lfloor t/N\rfloor}$. For odd $h$,
$\sum_{t=0}^{2N-1}f(t)e_{2N}(-ht)=\sum_{t<N}e_{2N}(-ht)-\sum_{t\ge N}e_{2N}(-ht)$;
substituting $t\to t+N$ in the second sum multiplies the summand by $(-1)^h=-1$, so the two
sums are equal and the total is $2\sum_{t<N}e_{2N}(-ht)=2\frac{1-e_{2N}(-hN)}{1-e_{2N}(-h)}
=\frac{4}{1-e_{2N}(-h)}$; dividing by $2N$ gives $\hat f(h)=c(h)$. For even $h$ the two sums are
equal and $\hat f(h)=0$. Fourier inversion gives the identity. The norm is
$|c(h)|=1/(N\sin(\pi h/(2N)))$ and $\sum_{h\ \mathrm{odd}}1/\sin(\pi h/(2N))$ is a standard
partial-harmonic sum giving the displayed asymptotic. $\square$

*Checked.* Identity on all $(x,y)\in(\mathbb Z/2N)^2$ for $N=7,11,13,15,21,35,55,77,143$:
max deviation $7.3\times10^{-15}$. Norms:

| $N$ | 7 | 11 | 13 | 15 | 21 | 35 | 55 | 77 | 143 |
|---|---|---|---|---|---|---|---|---|---|
| $\lVert c\rVert_1$ | 2.2022 | 2.4894 | 2.5957 | 2.6867 | 2.9008 | 3.2260 | 3.5137 | 3.7279 | 4.1220 |

The asymptotic formula agrees with the exact sum to all printed digits.

Note the shape: the weights are harmonic, $|c(h)|=1/(N\sin(\pi h/2N))\ge 1/N$ for every odd $h$,
with $|c(1)|\approx0.637$, and the two ends $h\approx1$ and $h\approx2N-1$ dominate. This is the reason
the $\ell^1$ bound is *not* a sparsity bound (§5).

---

## 2. Quadratic Gauss sums over $\mathbb Z/N$: laws, and self-reduction (proved + checked)

Here $N$ is odd and the modulus is $N$; the $\mathbb Z/2N$ case is recovered by the split
$x=r+2z$, $r\in\{0,1\}^m$, $z\in(\mathbb Z/N)^m$ (§2.5).

### 2.1 One variable

**Lemma 2 (classical; verified here).** For $\gcd(a,N)=1$,
$$\sum_{x\bmod N}e_N(ax^2+bx)=e_N\!\Big(-\frac{b^2}{4a}\Big)\Big(\frac{a}{N}\Big)\tau(N),
\qquad \tau(N)=\sum_{x\bmod N}e_N(x^2),\qquad \tau(N)^2=\Big(\frac{-1}{N}\Big)N .$$
More generally, with $g=\gcd(a,b,N)$:
$\sum_{x\bmod N}e_N(ax^2+bx)=g\sum_{x\bmod N/g}e_{N/g}\big(\frac ag x^2+\frac bg x\big)$;
after this reduction either $\gcd(a,N)=1$ (apply the law) or the sum is exactly $0$
(for a prime $p\mid a$ the $p$-component is a nontrivial linear sum).

*Checked.* (i) $\tau(N)^2=(\frac{-1}{N})N$ for $N=7,9,15,21,25,27,35,45,49,55,63,77,105,143$,
max relative error $2.4\times10^{-15}$. (ii) Exhaustive over **all** $(a,b)\bmod N$ for
$N=15,21,35,55$ (225, 441, 1225, 3025 pairs): max error $1.7\times10^{-14}$; the reduced cases
with $\gcd(a,b,N)>1$ number 105, 189, 385, 825, and the non-unit pivots 32, 56, 72, 144 — every
one of them is a proper factor of $N$.

Caveat, recorded honestly: the evaluator needs $\tau(N)$ as an input. Only
$\tau(N)^2=(\frac{-1}{N})N$ is public; the *sign/phase* of $\tau(N)$ is a single per-$N$ unit
whose computation is not claimed to be polynomial here. It is common to all branch amplitudes of
a fixed circuit (to a fixed power, see §3) and therefore cancels from every probability.

### 2.2 Matrix form

**Lemma 3 (classical Landsberg–Schaar type; verified here).** For symmetric integer $A$ with
$\gcd(\det A,N)=1$ and any $b$,
$$\sum_{x\in(\mathbb Z/N)^m}e_N(x^TAx+b^Tx)
=e_N\!\Big(-\tfrac14\,b^TA^{-1}b\Big)\Big(\frac{\det A}{N}\Big)\tau(N)^m .$$
*Proof sketch.* Complete the square with $c=\tfrac12A^{-1}b$; the shift is a bijection. For the
linear-term-free sum use CRT: over each $\mathbb Z/p^e$ diagonalise the nondegenerate form by
congruence (possible since $p$ is odd) and apply Lemma 2 to each diagonal entry; the product of
the Jacobi symbols is $(\det A\,|\,N)$ and the product of the $\tau$'s is $\tau(N)^m$. $\square$

*Checked.* Exhaustive over **all** symmetric $2\times2$ forms with unit determinant for $N=9$
(486 forms), $N=15$ (1800), and a 500-sample for $N=21$ (281 with unit det): **0 mismatches**.
Notably 48 of the 1800 ($N=15$) and 9 of the 281 ($N=21$) forms have no unit diagonal *and* no
unit off-diagonal entry, so symmetric Gaussian elimination cannot start — yet the law still holds.
Random symmetric $3\times3$: 69 forms over 7 moduli, max relative error $1.9\times10^{-12}$.
Complete-the-square with linear terms: 145 random forms over 7 moduli, max relative error
$5.4\times10^{-14}$.

### 2.3 The one-line evaluator

By the adjugate, $A^{-1}=(\operatorname{adj}A)/\det A$: the matrix inverse exists mod $N$ and is
computable in polynomial time **iff $\gcd(\det A,N)=1$**, computed by Euclid.

### 2.4 Self-reduction dichotomy

**Lemma 4.** The evaluator of Lemma 3 either returns the exact value, or returns a proper factor
of $N$, or meets a degenerate form ($\det A\equiv0\bmod N$).

* (a) $\gcd(\det A,N)\in(1,N)$: that gcd **is** a proper factor of $N$; no further input needed.
* (b) $\det A\equiv 0\bmod N$: the form is singular mod every prime. Sum over the radical
  $K=\ker(2A)$: since $Q(x+y)=Q(x)+Q(y)$ for $y\in K$, the sum factors as
  $|K|\cdot\sum_{\text{cosets}}e_N(Q)$ if $Q|_K\equiv0$, and is $0$ otherwise. The kernel size is
  $\prod_i\gcd(d_i,N)$ over the Smith invariants $d_i$ of $2A$; each gcd is $1$, $N$, or a proper
  factor. So degeneracy never forces a factor; it only forces the kernel census.

*Checked.* (i) Degenerate rank-one families over $N=15,21,35,55$: for $A=\operatorname{diag}(a,0)$,
$\sum_x e_N(ax^2+b_1x+b_2y)=N\,\mathbf 1[b_2\equiv0]\cdot\sum_x e_N(ax^2+b_1x)$, 60 random cases
per modulus, max relative error $5.4\times10^{-12}$. (ii) $(x+y)^2$: $\sum_{x,y}e_N((x+y)^2)=N\tau(N)$
checked for $N=15,21,35,55$. (iii) For random $2\times2$ forms, the fraction with
$1<\gcd(\det,N)<N$ is 19/40, 16/40, 13/40, 13/40, 9/40, 5/40 for $N=15,21,35,55,77,143$ — always a
factor when it happens.

### 2.5 Lifting to $\mathbb Z/2N$

Split $x=r+2z$ with $r\in\{0,1\}^m$ and $z\in(\mathbb Z/N)^m$:
$$Q(r+2z)=Q(r)+4z^TAz+4r^TAz+2b^Tz,\qquad
e_{2N}\big(Q(r+2z)\big)=e_{2N}(Q(r))\,e_N\big(2z^TAz+z^T(2Ar+b)\big).$$
So a $\mathbb Z/2N$ branch sum is $2^m$ odd-modulus sums, each handled by Lemma 3 with matrix
$2A$; the relevant pivot is $\det(2A)$.

*Checked end-to-end.* The chirp-interfered carry circuit
$|+\rangle^{\otimes2}\to C_1S_NC_2\to\mathrm{QFT}^{\otimes2}$, $C=e_{2N}(ax^2+by^2)$, was
evolved exactly and compared with $\sum_h c(h)\times$(closed-form branch Gauss sum from
Lemmas 2–3 via the split). Agreement to $7.7\times10^{-16}$ over 8 frequencies, 2 chirp sets,
$N=15,21,35,55$. The branches whose determinant gcd is proper (7/15, 7/21, 14/35, 22/55 for one
chirp) were enumerated directly — they are precisely the factor-exposing ones, with $\ell^1$
weight 0.57, 0.73, 0.98, 1.10 respectively.

---

## 3. Branch decomposition and the public-Jacobi-symbol property (proved)

**Theorem 1.** Every output amplitude of a $k$-carry circuit is
$$A=\sum_{\mathbf h\in\mathcal H^k}\Big(\prod_{j=1}^k c(h_j)\Big)A_{\mathbf h},\qquad
\|A_{\mathbf h}\|_2\le 1,$$
where $A_{\mathbf h}$ is the amplitude of the *pure Gaussian* circuit obtained by replacing the
$j$-th carry gate with the bilinear phase $e_M(h_jf_j(x))$. Over $\mathbb Z/M$, $A_{\mathbf h}$ is
a single (possibly degenerate) quadratic Gauss sum divided by $M^{s/2}$ (the number $s$ of summed
registers is fixed by the circuit); the degenerate case includes the delta sums of the plain
carry readout. This holds because QFT maps a quadratic-exponential vector to another one
(Poisson summation), so every branch amplitude is one Gauss sum.

Classify a tuple $\mathbf h$:

* **closed**: every $h_j$ is a unit mod $2N$ **and** every branch matrix has unit determinant;
* **exposing**: some $\gcd(\det A(\mathbf h),N)\in(1,N)$, or some $h_j$ is a non-unit;
* **degenerate**: all gcds lie in $\{1,N\}$ but some determinant vanishes mod $N$.

**Closed branches.** By Lemmas 2–3 and §2.5,
$$A_{\mathbf h}=\zeta_N^{\,s}\,\Phi(\mathbf h),$$
where $\Phi$ is computable in polynomial time from public data — Jacobi symbols
$(\det A(\mathbf h)\,|\,N)$, modular inverses, roots of unity — and $\zeta_N$ is a fixed per-$N$
unit (the $\tau$-phase). Consequently **no closed branch amplitude contains any CRT-local datum
at $p$ or $q$**: the only hidden-factor input in the whole expansion is the set of exposing
tuples itself.

**Exposing branches.** A proper gcd of $\det A(\mathbf h)$ with $N$ is literally a factor of $N$.
A non-unit label $h_j$ has $\gcd(h_j,2N)$ a proper factor. So an exposing tuple yields the
factorization by one gcd, and its amplitude is the one place where the CRT-local data at $p$ or
$q$ is genuinely needed (the branch sum is degenerate at one prime, nondegenerate at the other).

Two remarks that matter for the brief's questions.

1. This is exactly the hypothesized statement: the factorization enters *only* through branches
   where $p$ or $q$ divides a polynomial in $\mathbf h$ (the determinant is such a polynomial),
   and through labels that are themselves non-units.
2. On the QR question: for a *pure Gaussian* circuit (no switch to a different branch), all
   amplitudes are Gauss sums of unit-determinant forms, hence functions of Jacobi symbols only.
   *Checked:* the 0-carry chirp distribution is **identical** for $\mu$ a QR and $\mu$ a
   Jacobi $+1$ non-square, to $4\times10^{-18}$, for $N=21,35,55,77,143$. With one carry the
   distribution varies with $\mu$, but not in a QR-specific way: TV(QR,QR) = 0.2697, 0.2730,
   0.2820, 0.2950, 0.2941 and TV(nonQR,nonQR) = 0.2697, 0.2781, 0.2858, 0.3071, 0.2927 versus
   TV(QR,nonQR) = 0.1798, 0.2819, 0.2915, 0.3005, 0.2959 for $N=21,35,55,77,143$ — the
   cross-class distance never exceeds the within-class distance. No QR signal.

---

## 4. Sharp exceptional weight, and the factor-bias bound (proved)

Let $G=\|c\|_1=\Theta(\log N)$ be the per-gate weight and, for one carry gate,
$$B(N)=\sum_{h\ \mathrm{odd}}\ \sum_{\substack{p\mid N}}\ \mathbf 1\big[p\mid \Delta(h)\big]\,|c(h)|,
\qquad \Delta(h)=\det A(h)\ \text{(a polynomial in $h$ of degree $\le 2$)} .$$

**Lemma 5.** $B(N)=O\big(\log N/\min(p,q)\big)$.
*Proof.* Fix a prime $p\mid N$. The condition $p\mid\Delta(h)$ is a union of at most
$\deg_h\Delta$ residue classes mod $p$ (for one carry gate $\deg_h\Delta\le2$; for $k$
carries and $r$ registers the degree in each variable is $\le2r$). For one class
$h\equiv h_0\pmod p$,
$$|c(h)|=\frac{1}{N\sin(\pi h/(2N))}\le\frac{\pi}{2\min(h,2N-h)},$$
and $\sum_{j\ge0}\big(\frac{1}{h_0+jp}+\frac{1}{2N-h_0-jp}\big)\le\frac{2}{p}\ln(2N)+O(1/p)$.
Summing over the two primes and the degree gives the claim. (Non-unit labels are the special case
$\Delta=h$.) $\square$

**Theorem 2 (bias bound).** Let $\mathcal E$ be the set of exposing tuples of a $k$-carry circuit.
Then
$$\sum_{\mathbf h\in\mathcal E}\prod_{j=1}^k|c(h_j)|\;\le\;2kr\,G^{k-1}\Big(\frac{\ln(2N)}{p}
+\frac{\ln(2N)}{q}\Big)+O\big(krG^{k-1}(1/p+1/q)\big)\;=\;O\!\Big(\frac{kr\,(\log N)^k}{\min(p,q)}\Big),$$
with $r$ the number of registers.
Consequently, writing $|\psi_{\mathrm{closed}}\rangle$ for the sum of the closed branches,
$$\big\||\psi\rangle-|\psi_{\mathrm{closed}}\rangle\big\|_2\le \varepsilon_k,
\qquad \mathrm{TV}\big(P_N,P_N^{\mathrm{closed}}\big)\le 2\varepsilon_k,
\qquad \varepsilon_k=O\!\Big(\frac{kr\,(\log N)^k}{\min(p,q)}\Big).$$
*Proof.* Each branch state has norm $\le1$, so the $\ell^2$ deviation is at most the total weight
of the exceptional tuples; expand
$\prod|c|$ and use $\prod_{\text{all}}-\prod_{\text{closed}}\le kG^{k-1}B$ (union bound). The TV
bound follows from $\big\||A|^2-|A'|^2\big\|_1\le\|A-A'\|_2\|A+A'\|_2$. $\square$

For balanced $N$, $\min(p,q)\asymp\sqrt N$: the factor-dependent part of every amplitude, and of
every output distribution, is $O\big((\log N)^k/\sqrt N\big)$ — exponentially small.

*Checked.* For the $k=1$ Fourier readout the exact split $A=A_{\text{unit}}+A_{\text{bad}}$ gives
(leak of $A_{\text{bad}}$ outside proper-gcd frequencies $\le1.1\times10^{-16}$ in every case):

| $N$ | $\lVert A_{\text{bad}}\rVert_2$ | bad-label weight | $\big\|\,\lvert A\rvert^2-\lvert A_{\text{unit}}\rvert^2\big\|_1$ | $2\lVert A_{\text{bad}}\rVert_2$ |
|---|---|---|---|---|
| 15 | 0.38911 | 0.92962 | 0.19957 | 0.77822 |
| 21 | 0.36310 | 0.92455 | 0.25480 | 0.72620 |
| 35 | 0.24640 | 0.69599 | 0.12834 | 0.49279 |
| 55 | 0.22003 | 0.66051 | 0.08773 | 0.44007 |
| 77 | 0.16961 | 0.54285 | 0.04164 | 0.33922 |
| 143 | 0.11923 | 0.42047 | 0.02169 | 0.23845 |

The norm bound and the TV bound both hold with room; the bad weight itself decays like
$\log N/\min(p,q)$.

---

## 5. The proposed polylog simulation is refuted as a consequence of the $\ell^1$ bound (proved)

The brief's step 1 proposed deducing a simulation in
$\operatorname{poly}(\log N,(C\log N)^k,1/\epsilon)$. The $\ell^1$ norm is $(\Theta(\log N))^k$, a
quantity that *is* polynomially bounded in $\log N$ — but the $\ell^1$ norm is not a sparsity
bound:

**Theorem 3.** Truncating the carry expansion to the low-frequency window
$h\le H$ or $h\ge 2N-H$ leaves the $\ell^1$ tail
$$\sum_{\substack{H<h<2N-H\\ h\ \mathrm{odd}}}|c(h)|\;\ge\;\frac{2}{\pi}\ln\frac{N}{H}-O(1).$$
Hence an additive error $\epsilon$ needs $H\ge 2N\,e^{-\pi\epsilon/2-O(1)}$. Moreover
$\min_h|c(h)|=1/N$, so no weight-threshold rule can discard a positive fraction of the branches:
capturing all but $\epsilon$ of the weight requires $\Theta(N)$ branches. For $k$ gates the exact
branch count is $N^k$.
*Proof.* On $H<h\le N$, $\sin(\pi h/(2N))\le \pi h/(2N)$ gives $|c(h)|\ge 2/(\pi h)$; sum over odd
$h$ and double by the symmetry $h\leftrightarrow2N-h$. $\square$

*Checked* (exact amplitude of $S_N|+\rangle^{\otimes2}$ vs its truncations; error is at most the
tail, and no cancellation rescue occurs):

| $N$ | max$\lvert A\rvert$ | $H$ | kept | tail | $\lVert A-A_H\rVert_\infty$ |
|---|---|---|---|---|---|
| 15 | 1.00e-1 | 5 | 6/15 | 0.7130 | 6.00e-2 |
| 15 | | 11 | 12/15 | 0.2030 | 3.78e-2 |
| 143 | 1.28e-2 | 5 | 6/143 | 2.1694 | 1.27e-2 |
| 143 | | 47 | 48/143 | 0.8337 | 9.51e-3 |
| 143 | | 95 | 96/143 | 0.3443 | 6.19e-3 |
| 143 | | 143 | 143/143 | 0 | 1.3e-16 |

So the truncation error tracks the harmonic tail and vanishes only when *every* branch is kept.
The claimed $\operatorname{poly}(\log N,(C\log N)^k,1/\epsilon)$ simulation does not follow from
the $\ell^1$ bound, and the standard route provably needs exponentially many terms.

What *is* true (and is the correct replacement for step 1): **each branch is evaluable in
polynomial time** by Lemmas 2–5 (up to the global unit $\zeta_N$, and up to the
factor-exposing branches, which return a factor instead). The total is an $N^k$-term complete
exponential sum of Kloosterman/Salié type with harmonic weights; no polynomial-time algorithm for
it is known, and none is claimed here. This is the honest boundary of the "BPP simulation" story:
a simulation theorem would have to evaluate these complete sums, not truncate them.

---

## 6. Finite checks: exact statevector bias experiments, $k=1,2,3$

All numbers are exact statevector simulations over $(\mathbb Z/2N)^2$ (or $(\mathbb Z/2N)^3$),
with $\mathrm{Bad}$ = at least one measured register has $1<\gcd(u,N)<N$; $\mathrm{frac}$ is the
same probability for the uniform distribution (the "random guess" baseline).

### 6.1 Sequential carries $|+\rangle^{\otimes2}\to(S_N\,\mathrm{QFT})^k$, measure

| $N$ | $p,q$ | $k$ | maxP | TV | mass$_{\rm Bad}$ | frac$_{\rm Bad}$ | excess |
|---|---|---|---|---|---|---|---|
| 15 | 3,5 | 1 | 0.01000 | 0.3233 | 0.7628 | 0.6400 | +0.1228 |
| 15 | | 2 | 0.30703 | 0.8443 | 0.5264 | 0.6400 | −0.1136 |
| 15 | | 3 | 0.02984 | 0.4678 | 0.6142 | 0.6400 | −0.0258 |
| 21 | 3,7 | 1 | 0.00543 | 0.3497 | 0.6629 | 0.6168 | +0.0461 |
| 21 | | 2 | 0.42007 | 0.8484 | 0.3793 | 0.6168 | −0.2375 |
| 21 | | 3 | 0.01880 | 0.4039 | 0.6126 | 0.6168 | −0.0042 |
| 35 | 5,7 | 1 | 0.00228 | 0.3748 | 0.5272 | 0.4898 | +0.0374 |
| 35 | | 2 | 0.46983 | 0.8451 | 0.2527 | 0.4898 | −0.2371 |
| 35 | | 3 | 0.00873 | 0.4428 | 0.4982 | 0.4898 | +0.0084 |
| 55 | 5,11 | 1 | 0.00098 | 0.3847 | 0.4698 | 0.4443 | +0.0255 |
| 55 | | 2 | 0.54467 | 0.8468 | 0.2534 | 0.4443 | −0.1909 |
| 55 | | 3 | 0.00355 | 0.4299 | 0.4592 | 0.4443 | +0.0149 |
| 77 | 7,11 | 1 | 0.00053 | 0.3735 | 0.4103 | 0.3724 | +0.0379 |
| 77 | | 2 | 0.55916 | 0.8493 | 0.1764 | 0.3724 | −0.1960 |
| 77 | | 3 | 0.00223 | 0.4433 | 0.4075 | 0.3724 | +0.0351 |
| 143 | 11,13 | 1 | 0.00016 | 0.3918 | 0.3005 | 0.2840 | +0.0165 |
| 143 | | 2 | 0.59154 | 0.8547 | 0.1277 | 0.2840 | −0.1563 |
| 143 | | 3 | 0.00070 | 0.4299 | 0.3050 | 0.2840 | +0.0210 |

Readings:

* $k=1$: the distribution is far from uniform (TV 0.32–0.39) but its proper-gcd mass *tracks the
  uniform baseline*; the excess falls from $+0.123$ ($N=15$) to $+0.017$ ($N=143$).
* $k=2$: the distribution concentrates (up to $0.592$) at a **single trivial outcome** — the top
  outcome is always $(0,0)$ or $(N,0)$/$(0,N)$-type, i.e. $\gcd=N$, not a proper factor. The proper-gcd
  mass is *below* the baseline. The concentration is real but carries no factor information.
* $k=3$: back to a spread-out distribution, mass$_{\rm Bad}$ = baseline $+\le0.035$.
* No final QFT (computational readout): $k=1$ is exactly uniform (TV 0), as it must be for a
  diagonal phase; $k=2$ reproduces the $k=1$-with-QFT distribution.

### 6.2 Chirp interferometry and interval/threshold gates

$C_1S_NC_2$ with $C=e_{2N}(ax^2+by^2)$, worst case over the 81 public parameter sets in
$\{0,1,2\}^4$: worst excess $+0.1764$ ($N=15$), $+0.1211$ (21), $+0.0826$ (35), $+0.0447$ (55),
$+0.0379$ (77); maxP never exceeds $7.7\times10^{-3}$. The interval/threshold gate
$G(x,y)=-1$ on $xy\bmod2N\in[a,b)$, $+1$ outside, worst case: $+0.1228$, $+0.0461$, $+0.0688$
for $N=15,21,35$ — the worst case is the half-range interval $[0,N)$, i.e. nothing better than
$S_N$ itself.

### 6.3 Three registers: $S_N(x,y)S_N(y,z)$, QFT on all three

| $N$ | maxP | TV | mass$_{\rm Bad}$ | frac$_{\rm Bad}$ | excess |
|---|---|---|---|---|---|
| 15 | 0.00223 | 0.7689 | 0.6890 | 0.7840 | −0.0950 |
| 21 | 0.00107 | 0.7871 | 0.6662 | 0.7628 | −0.0965 |
| 35 | 0.00035 | 0.8133 | 0.5039 | 0.6356 | −0.1317 |
| 55 | 0.00013 | 0.8408 | 0.4597 | 0.5857 | −0.1260 |

Multi-register carries do not help: the proper-gcd mass is *below* the uniform baseline.

**Summary of the finite evidence.** Across $k=1,2,3$, sequential, chirp-interfered, interval and
multi-register circuits, the factor-revealing mass is the uniform baseline $\Theta(1/p+1/q)$ plus
an excess $\le0.18$ at $N=15$ decaying with $N$ (and negative in several families). Nothing
approaches $1/\operatorname{poly}(\log N)$; the observed behaviour is exactly the
$\Theta(1/\min(p,q))$ scaling predicted by Theorem 2.

---

## 7. Mixed modulus: what changes and what does not

Three separate questions.

### 7.1 Modular-remainder phases are still sparse, with the same profile

**Checked.** For $Q$ a power of two above $4N^2$ and $k\approx jQ/(4N)$,
$$e_Q\big(k(z\bmod N)\big)=\sum_{h=0}^{N-1}\alpha_h\,e_N(hz),
\qquad
\alpha_h=\frac1N\,\frac{1-e_Q(kN)}{1-e^{2\pi i(k/Q-h/N)}},$$
verified exactly (max error $3.1\times10^{-15}$) for $N=15,35,55,77$. The $\ell^1$ norms at
$k\approx Q/(4N),Q/(2N),3Q/(4N),5Q/(4N)$:

| $N$ | $\lVert\alpha\rVert_1$ | $1+\frac2\pi\ln N$ |
|---|---|---|
| 15 | 2.208, 2.687, 2.222, 2.194 | 2.724 |
| 35 | 2.582, 3.226, 2.604, 2.581 | 3.263 |
| 55 | 2.788, 3.514, 2.804, 2.790 | 3.551 |
| 77 | 2.943, 3.728, 2.950, 2.935 | 3.765 |

The maximum is at $k\approx Q/(2N)$, and there the coefficient profile is the carry profile to
$3\times10^{-3}$: for $N=15$ sorted $|\alpha|$ = 0.64026, 0.63530, 0.21601, … versus sorted
$|c|$ = 0.63778, 0.63778, 0.21574, …, with $\lVert\alpha\rVert_1=2.68668$ versus
$\lVert c\rVert_1=2.68671$. So a **modulus change alone does not break the obstruction**: the
mixed-modulus diagonal arithmetic gate sits in the same $\ell^1$-sparse bilinear class as $S_N$,
and inherits §3–§4 verbatim (its branch determinants are again polynomials in $h$, of degree 2).

### 7.2 Period combs have a different Fourier geometry

**Checked.** The indicator of the coset $\{x\equiv0\bmod N\}\subset\mathbb Z/Q$ (a period comb,
$Q/N$ teeth) has $\ell^1$ norm 10.42, 18.91, 24.46 for $N=15,35,55$ ($\ln Q$ = 6.93, 9.01, 9.70)
— *larger* than the carry gate's, so "$\ell^1$ per gate" is not the discriminating invariant. The
discriminating fact is *where* the large coefficients sit:

* comb: the top-12 frequencies are multiples of $Q/N$ to within 0.006, 0.001, 0.000 (units of
  $Q/N$); the positions divided by $Q/N$ are integers (e.g. 0, 7, 14, 61, 68, 75, 82, 136 for
  $N=143$, $Q=2^{14}$);
* carry gate: the top labels are the harmonic ends, $h\in\{1,3,5,7,279,281,283,285\}$ for
  $N=143$, with no arithmetic progression.

A lattice-supported spectrum is exactly what a QFT turns into a period readout (a Dirichlet
kernel). The carry gate has no such structure: its support is *all* odd residues with harmonic
weights.

### 7.3 Branch counts

**Checked.** Carry gate, $N=143$: 143 branches, total weight 4.1220, min weight $1/N=0.00699$;
keeping $|c(h)|\ge0.1$ keeps 6 branches (47.4% of the weight), $\ge0.01$ keeps 70 (86.0%), and
only all 143 reach 100%. Period comb, $N=143$, $Q=2^{14}$: 16384 Fourier branches; the 503 largest
carry 95.3% of the weight, 1635 carry 98.6%. Both need $\Theta(N)$–$\Theta(Q)$ branches; the
difference is the lattice coherence, not the count.

### 7.4 What actually escapes the obstruction

The Gaussian branch calculus applies to gates that are *diagonal* and whose symbol is a quadratic
exponential (or, after expansion, a sum of bilinear phases on a cyclic group). The Shor
mechanism needs a **non-diagonal permutation** creating a hidden period:
$|x\rangle|y\rangle\mapsto|x\rangle|y\,a^x\bmod N\rangle$. That gate is not a diagonal phase, has
no $\ell^1$ branch expansion of the required form, and its orbit structure (period
$r=\operatorname{ord}_N(a)$, a hidden divisor of $\lambda(N)$) is precisely the lattice that
§7.2 shows the carry gate cannot produce. Consistently with the brief's own observation: for a
*fixed/measured* modular-remainder phase the object is bilinear (Gaussian, obstruction applies);
*coherent multi-step multiplication* introduces the cubic phase $e_N(kxy)$ with a third register,
i.e. Kloosterman/hyperbolic constraints, and leaves the quadratic Gauss-sum calculus.

So the comparison is not "pure $\mathbb Z/2N$ bad, mixed modulus good"; it is
"diagonal arithmetic (any modulus) $\subseteq$ Gaussian class, obstruction applies; non-diagonal
period creation $\not\subseteq$ Gaussian class, obstruction does not apply".

---

## 8. Answers to the brief, and surviving openings

**Constructive.** Can $O(1)$ carry/threshold gates amplify a factor-dependent bias to
$1/\operatorname{poly}(\log N)$? No. The sharp bound is Theorem 2:
$O\big(k^2(\log N)^k/\min(p,q)\big)$ on the factor-dependent part of every amplitude and every
distribution. The measured proper-gcd mass is $\Theta(1/\min(p,q))$ (uniform baseline) plus an
excess that decreases with $N$; no family tested (sequential $k=1,2,3$, chirp, interval,
three-register) exceeds $+0.18$ at $N=15$, and at $N=143$ the excess is $\le+0.021$.

**Obstructive.** Theorem 2 is the advertised sharp bound. The brief's guess
$O((C\log N)^k/\min(p,q)^{1/2})$ is weaker than what the structure gives; the correct power is
$1/\min(p,q)$, because the exceptional condition is a polynomial congruence mod $p$ or $q$ (a
union of $\le\deg$ residue classes), whose weight is $O(\log N/p)$.

**The $\ell^1$-based BPP simulation theorem is not available.** Per *branch* it is true
(Theorem 1 + Lemma 4: polytime value, or a factor). The total is an $N^k$-term complete
exponential sum, and Theorem 3 shows that the truncation route provably needs exponentially many
terms. This is the precise failure of the proposed step-1 deduction.

**Mixed modulus.** Verified in three senses: (i) modular-remainder phases have the same
$O(\log N)$ $\ell^1$ profile as the carry gate (at resonance, literally the same multiset of
coefficient magnitudes), so changing modulus does not by itself break anything; (ii) period combs
have a lattice-supported spectrum and a different coherence structure, which is what a QFT reads
out; (iii) the escape requires non-diagonal period creation (modular multiplication /
exponentiation), which is outside the Gaussian gate set.

**Openings.**

1. *Unconditional pure-model obstruction.* Theorems 1–2 bound only the factor-dependent
   *deviation* from the closed-branch distribution. The closed part is a public function of $N$
   but an $N^k$-term exponential sum. To prove that the proper-gcd mass itself is
   $O((1/p+1/q)\,\mathrm{polylog}\,N)$, one needs a fourth-moment/equidistribution estimate for
   these complete sums. The finite data support the estimate strongly (excess $\le0.12$ at
   $N=15$, $\to0.017$ at $N=143$). This is the one genuine analytic gap; it is a statement about
   a public exponential sum, not about hidden factors.
2. *Complexity of the closed sums.* If they have a polynomial-time algorithm, the pure model is
   BPP-simulable; with (1) it would be provably useless for factoring, and with a large
   proper-gcd mass it would put factoring in BPP. The dichotomy is exact.
3. *The $\tau(N)$ phase.* The only non-public unit in closed amplitudes. $\tau(N)^2$ is public and
   the phase appears to the same power in every branch of a fixed circuit (hence cancels from all
   probabilities). Whether the phase itself is polynomial-time computable is a side question not
   needed here.
4. *Mixed modulus.* A clean characterization of the minimal non-diagonal gate that creates a
   hidden period, and whether any *constant-carry* construction with a hidden period exists at
   all, is the natural continuation. Note that the "constant-carry" restriction is what makes the
   pure model a Gaussian object; Shor's period-finding is not constant-carry in this sense.

## 9. Reproduction

`python3 checks/constant_carry_gaussian.py` → 56 checks, 0 failures. Every table above is
printed by the script; the statevector experiments are exact dense simulations over
$(\mathbb Z/2N)^2$ for $N\le143$ and $(\mathbb Z/2N)^3$ for $N\le55$; the Gauss-sum checks are
exhaustive where stated and use the fixed seeds `20261209` (forms), `N` (2×2 sampling), and the
listed parameter grids. Software: Python 3.14, numpy 2.5.4.
