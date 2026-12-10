# Gamma_0(N) low-height scattering (Approach 1): full matrix, determinant/trace, and the primitivity/geodesic barrier

**Date:** 2026-12-09. **Scope:** $N=pq$ squarefree, $p<q$ odd primes;
cusps $\infty,1/p,1/q,0$. **Script:**
`checks/gamma0_scattering_analytic.py` (standalone; run with
`python3 checks/gamma0_scattering_analytic.py`; observed exit 0 in 16 s).
**Stack:** python 3.14.8, mpmath 1.4.1, sympy 1.14.0, numpy 2.5.4.

Status labels used below:

* **Derived** — algebraic derivation, checked symbolically where feasible.
* **Verified** — exact identity checked numerically by the script.
* **Experiment** — finite computation, not a proof of a general statement.
* **Assumption / no-go** — explicitly not proved here; stated as a barrier.

---

## 0. Conventions (important for exact constants)

* $E_{\mathfrak a}(z,s)$ is the canonical cusp Eisenstein series: at its own
  cusp the constant term is $v^s + \phi_{\mathfrak a\mathfrak a}(s)v^{1-s}$
  with coefficient $1$ on $v^s$.
* The **standard** scattering matrix $\Phi^{std}_N(s)$ uses width-normalized
  scaling matrices (so that translations in the stabilizer are by $1$).
  A rescaling of the height at cusp $f$ by the width
  $h_f = N/f$ changes the entries by
  $\Phi^{std}_{fg} = h_f^{-s}h_g^{1-s}\,\Phi^{gauge}_{fg}$; the determinant
  is *not* invariant under this gauge, the width-normalized convention is
  the one below.  The trace formula's scattering determinant is in this
  convention.
* $\phi_1(s)=\dfrac{\sqrt\pi\,\Gamma(s-\frac12)\zeta(2s-1)}{\Gamma(s)\zeta(2s)}$
  is the level-1 scattering entry, with
  $\operatorname{Res}_{s=1}\phi_1=3/\pi$ and $\phi_1(1/2)=-1$.
* Canonical level-1 Eisenstein series $E_1(z,s)$ has constant term
  $y^s+\phi_1(s)y^{1-s}$ and Fourier expansion
  \[
  E_1(z,s)=y^s+\phi_1(s)y^{1-s}
  +\frac{2\pi^s}{\Gamma(s)\zeta(2s)}\sqrt y
   \sum_{n\ne0}|n|^{s-1/2}\sigma_{1-2s}(|n|)K_{s-1/2}(2\pi|n|y)e^{2\pi inx}.
  \]
  The script verifies $E_1(z,s)=E_1(-1/z,s)$ and
  $E_1(z,s)=\phi_1(s)E_1(z,1-s)$ to $10^{-40}$.

---

## 1. The full $4\times 4$ scattering matrix

### 1.1 Derivation (Derived)

Cusps of $\Gamma_0(N)$ are $1/f$, $f\mid N$.  For a cusp pair $(f,B)$ the
leading coefficient of $E_1(Bz,s)$ at cusp $1/f$ (in the
$\sigma_f=(1,0;f,1)$ coordinate) is
\[
L_{f,B}(s)=\left(\frac{\gcd(f,B)^2}{B}\right)^{s}.
\]
The canonical cusp Eisenstein series are obtained by inverting the transpose
of this matrix, $A(s)=(L(s)^T)^{-1}$.  The functional equation of the
$\{E_1(Bz,s)\}$ is scalar with factor $\phi_1(s)$, and after the width gauge
\[
\Phi^{std}_N(s)=\phi_1(s)\,D(s)\,A(s)A(1-s)^{-1}D(1-s)^{-1},
\qquad D_f(s)=(N/f)^{-s}.
\]
For $N=pq$ this evaluates to the closed form below.  Writing
\[
a(s)=\frac{p-p^{2s}}{p^s(p-1)},\qquad
b(s)=\frac{q-q^{2s}}{q^s(q-1)},\qquad
D_N(s)=\frac{(p-1)(q-1)}{(p^{2s}-1)(q^{2s}-1)},
\]
in the cusp order $(\infty,1/p,1/q,0)$:
\[
\boxed{\;
\Phi^{std}_N(s)=\phi_1(s)D_N(s)
\begin{pmatrix}
1&-b&-a&ab\\
-b&1&ab&-a\\
-a&ab&1&-b\\
ab&-a&-b&1
\end{pmatrix}\; } \tag{1.1}
\]
Equivalently, in the divisor ordering $(1,p,q,N)$ (i.e.\ the $p$-index is
the first factor), the matrix is the tensor product of the two $2\times2$
blocks
$X=\begin{pmatrix}1&-a\\-a&1\end{pmatrix}$ and
$Y=\begin{pmatrix}1&-b\\-b&1\end{pmatrix}$; the displayed matrix (1.1)
is this tensor product after the permutation to the cusp order
$(\infty,1/p,1/q,0)$.  Consequently
\[
\boxed{\operatorname{Tr}\Phi^{std}_N(s)=4\,\phi_1(s)D_N(s)}, \tag{1.2}
\]
\[
\boxed{\det\Phi^{std}_N(s)=\phi_1(s)^4\prod_{\ell\mid N}
\left(\frac{\ell^{2-2s}-1}{\ell^{2s}-1}\right)^2}, \tag{1.3}
\]
and the four eigenvalues are
\[
\phi_1(s)D_N(s)\,(1\pm a(s))(1\pm b(s)). \tag{1.4}
\]
The matrix is symmetric, satisfies $\Phi(s)\Phi(1-s)=I$, and obeys the
Fricke relations
$\Phi_{\infty\infty}=\Phi_{00}$, $\Phi_{1/p,1/p}=\Phi_{1/q,1/q}$,
$\Phi_{\infty,1/p}=\Phi_{0,1/q}$, $\Phi_{\infty,1/q}=\Phi_{0,1/p}$.

**Key structural consequence.**  *Every* entry of $\Phi^{std}_N(s)$ is
$\phi_1(s)D_N(s)$ times an elementary factor built from $a(s),b(s)$.  An
overall factor $D_N$ can be cancelled by a ratio, but the ratio then
exposes $a$ or $b$, i.e. one of $p,q$ individually (e.g.
$\Phi_{0,1}/\Phi_{0,0}=-b$, $\Phi_{0,1}/\Phi_{0,2}=b/a$).  No entry and no
ratio is a function of $N$ alone: $D_N$ is the ratio of the local Euler
factors at $p$ and $q$.

### 1.2 Numerical verification (Verified)

Script output, cusp order $(\infty,1/p,1/q,0)$, $40$-digit arithmetic:

| check | $N=15$ | $N=21$ | $N=35$ | $N=55$ |
|---|---|---|---|---|
| symmetry $\max|\Phi-\Phi^T|$ | $6.5\cdot10^{-41}$ | $4.9\cdot10^{-41}$ | $3.1\cdot10^{-41}$ | $5.1\cdot10^{-41}$ |
| FE $\max|\Phi(s)\Phi(1-s)-I|$ | $7.0\cdot10^{-41}$ | $6.9\cdot10^{-41}$ | $4.8\cdot10^{-41}$ | $5.1\cdot10^{-41}$ |
| $\det$ relative error | $5.8\cdot10^{-41}$ | $1.1\cdot10^{-40}$ | $4.3\cdot10^{-41}$ | $2.4\cdot10^{-41}$ |
| trace relative error | $2.1\cdot10^{-41}$ | $3.4\cdot10^{-41}$ | $2.3\cdot10^{-41}$ | $1.6\cdot10^{-41}$ |
| entrywise $(1.1)$ error | $9.5\cdot10^{-41}$ | $6.5\cdot10^{-41}$ | $6.9\cdot10^{-41}$ | $5.1\cdot10^{-41}$ |
| Fricke error | $7.3\cdot10^{-41}$ | $6.5\cdot10^{-41}$ | $2.6\cdot10^{-41}$ | $7.0\cdot10^{-41}$ |
| $\Phi(1/2)+I$ | $2.3\cdot10^{-41}$ | $2.3\cdot10^{-41}$ | $2.3\cdot10^{-41}$ | $1.2\cdot10^{-41}$ |

Prime controls ($2\times2$ case, cusp order $(\infty,0)$):
$N=97,103$ give symmetry $\le6\cdot10^{-44}$, FE $2.3\cdot10^{-41}$,
$\det$-formula relative error $\le4\cdot10^{-41}$, and
$\phi_{\infty\infty}=\phi_1 D_p$ to $10^{-44}$.

Independent checks of the two hardest entries:

* **$\phi_{\infty\infty}$ vs Dirichlet series.**  At $s=3$ and $s=3+0.7i$
  (absolute convergence), the direct sum
  $\sum_{N\mid c}\varphi(c)c^{-2s}$ over $c\le6000$ divided by the full sum
  matches $D_N(s)$ to $\le5\cdot10^{-18}$ for all four semiprimes.
* **Off-diagonal entry $\Phi_{\infty,1/p}$.**  A direct lattice-sum
  evaluation of $E_\infty$ near cusp $1/3$ for $N=15$ at $s=3$
  (cutoffs $c\le2400$, $|d|\le6000$, $u$-average over the period $5$)
  gives the constant term $B=6.5959684\cdot10^{-4}$ versus the predicted
  $q^{s-1}\Phi^{std}_{\infty,1/p}=6.5959845\cdot10^{-4}$
  (relative difference $2.4\cdot10^{-6}$, truncation-limited).  The
  leading coefficient at that cusp fits to $A=-4.6\cdot10^{-16}$, i.e.\ $0$.

The tensor form was also checked symbolically: all sixteen entries of
$\Phi^{std}/(\phi_1D_N)$ equal the corresponding entries of
$Y(b)\otimes X(a)$ after simplification (0 nonzero differences of 16).
The determinant identity follows from
$A(p-1)^2-(p-A)^2=(A-1)(p^2-A)$ with $A=p^{2s}$ (checked symbolically).

### 1.3 Special values (Verified)

\[
\Phi^{std}_N(1/2)=-I,\qquad \det\Phi^{std}_N(1/2)=1. \tag{1.5}
\]
At $s=0$ and $s=1$ the basis matrix degenerates, but the determinant has
finite nonzero limits (approached as $s\to0,1$ and checked numerically;
the differences decrease linearly in the step, as expected):
\[
\det\Phi^{std}_N(0)=\frac{\pi^4}{81}\prod_{\ell\mid N}
 \frac{(\ell^2-1)^2}{4(\log\ell)^2}, \tag{1.6}
\]
\[
\det\Phi^{std}_N(1)=\frac{81}{\pi^4}\prod_{\ell\mid N}
 \frac{4(\log\ell)^2}{(\ell^2-1)^2},\qquad
\det\Phi^{std}_N(0)\det\Phi^{std}_N(1)=1. \tag{1.7}
\]
Numerically for $N=15$: $\det(0)=886.2568124588755$,
$\det(1)=1.128341115060712\cdot10^{-3}$; for $N=55$:
$\det(0)=41857.23985280710$, $\det(1)=2.389072962088627\cdot10^{-5}$;
at $\varepsilon=10^{-5}$ the matrix determinant differs from the limits by
$0.119$ ($N=15$) and $8.69$ ($N=55$), shrinking by a factor $10$ when
$\varepsilon$ shrinks by $10$.  Also
\[
\operatorname{Res}_{s=1}\phi_{\infty\infty}(s)
=\frac{3}{\pi}D_N(1)=\frac{1}{\operatorname{vol}(\Gamma_0(N)\backslash\mathbb H)},
\tag{1.8}
\]
checked to $10^{-43}$.

The products $\prod_{\ell\mid N}(\log\ell)^2/(\ell^2-1)^2$ in (1.6)–(1.7)
are the kind of constants entering Kronecker-limit / Selberg-determinant
bookkeeping; they already contain the factorization through $\ell=p,q$.

---

## 2. Low height $s=i/\log N$: do $\det$ and $\operatorname{Tr}$ recover $p,q$?

### 2.1 What the formulas say (Derived)

By (1.2) the trace is exactly four times the $\infty\infty$ entry, so it
carries no information beyond $D_N$.  By (1.3) the determinant is a
symmetric function of $p^{2s},q^{2s}$:
\[
\det\Phi^{std}_N(s)=\phi_1(s)^4\prod_{\ell=p,q}
\left(\frac{\ell^2-\ell^{2s}}{\ell^{2s}(\ell^{2s}-1)}\right)^2 .
\]
At $s=i/\log N$, $p^{2s}=e^{2i\log p/\log N}$ and
$q^{2s}=e^{2i\log q/\log N}$ depend only on the ratio $\log p/\log N$.
Thus both the trace and the determinant are explicit smooth functions of
the single real unknown $u=p+q$ (with $pq=N$).

### 2.2 Numerical inversion (Verified, finite experiment)

Given the *computed value* (from the explicit formula with the true
$p,q$), Newton inversion of the explicit map $u\mapsto$ value recovers
$p+q$:

| $N$ | trace inversion error in $u$ | determinant inversion error in $u$ |
|---|---|---|
| $15$ | $4.8\cdot10^{-41}$ | $1.3\cdot10^{-40}$ |
| $21$ | $4.2\cdot10^{-40}$ | $1.8\cdot10^{-40}$ |
| $35$ | $1.2\cdot10^{-39}$ | $7.2\cdot10^{-40}$ |
| $55$ | $1.5\cdot10^{-39}$ | $4.7\cdot10^{-40}$ |
| $1009\cdot1013=1022117$ | $5.5\cdot10^{-37}$ | $1.4\cdot10^{-36}$ |
| $10007\cdot10009$ | $1.5\cdot10^{-35}$ | $1.2\cdot10^{-35}$ |
| $100003\cdot100019$ | $1.3\cdot10^{-34}$ | $2.7\cdot10^{-35}$ |

Precision scaling for $N=10000019\cdot10000079\approx10^{16}$:

| decimal digits | $|u_{\rm rec}-(p+q)|$ |
|---|---|---|
| 8 | $3.4$ |
| 10 | $0.041$ |
| 12 | $1.7\cdot10^{-4}$ |
| 14 | $2.8\cdot10^{-6}$ |
| 18 | $9.6\cdot10^{-10}$ |
| 25 | $6.2\cdot10^{-17}$ |

Recovering the integer $p+q$ needs error $<0.5$; the observed threshold is
about $\tfrac12\log_{10}N$ digits, i.e.\ $O(\log N)$ bits, polynomial in
the input length.  The conditioning is consistent with
$\partial_u\operatorname{Tr}\asymp\sqrt N$ versus
$|\operatorname{Tr}|\asymp N$.

**Statement (verified on the tested range; not a general theorem).**
The exact value of $\operatorname{Tr}\Phi^{std}_N(i/\log N)$ or
$\det\Phi^{std}_N(i/\log N)$ determines $p+q$, hence the factorization.
Since factoring $N$ gives the value from (1.1)–(1.3), evaluating the
low-height invariant is *polynomial-time equivalent to factoring* on the
tested instances (the forward direction is trivial, the reverse is the
Newton inversion above; a global proof would need a Jacobian
nonvanishing/uniqueness bound, not attempted here).

In particular the low-height scattering determinant is **not** a
factorization-blind analytic object: it is a complete factoring invariant.
The obstruction to using it is evaluation, not information.

---

## 3. Epstein / Chowla–Selberg vs the primitivity obstruction

### 3.1 Exact Möbius decomposition (Derived, Verified)

For squarefree $N$, with canonical $E_1$,
\[
\boxed{
E_\infty^{\Gamma_0(N)}(z,s)
=\frac{1}{\prod_{\ell\mid N}(1-\ell^{-2s})}
 \sum_{h\mid N}\frac{\mu(N/h)}{(N/h)^{2s}h^s}\,E_1(hz,s)} \tag{3.1}
\]
For $N=pq$:
\[
E_\infty=\frac{1}{(1-p^{-2s})(1-q^{-2s})}
\Big[\frac{E_1(Nz)}{N^{2s}}
-\frac{E_1(pz)}{p^s q^{2s}}
-\frac{E_1(qz)}{p^{2s}q^s}
+\frac{E_1(z)}{N^s}\Big]. \tag{3.2}
\]
The primitive condition $\gcd(c,d)=1$ in the cusp sum is exactly what
produces the hidden $E_1(pz),E_1(qz)$ terms with coefficients depending on
*both* primes.  Numerical verification at $z=0.3+2i$, $s=3$:
direct primitive lattice sum vs (3.1) agree to $1.3\cdot10^{-12}$ ($N=15$)
and $3.9\cdot10^{-13}$ ($N=55$).

Normalization warning: the unprimitivized lattice sum is
\[
\sum_{(c,d)\ne0,\;N\mid c}\frac{y^s}{|cz+d|^{2s}}
=2N^{-s}\zeta(2s)\,E_1(Nz,s) \tag{3.3}
\]
with the factor $2$ from the $\pm$ identification of primitive pairs and
the factor $N^{-s}$ from the height rescaling $y\mapsto Ny$.  The
assignment's stated identity omits these constants; it holds for the
non-canonical normalization $\widetilde E_1(w,s):=2N^{-s}E_1^{\rm canon}(w,s)$
at $w=Nz$ (or with $E_1$ defined using $(Ny)^s$ in place of $y^s$).
Checked to $4\cdot10^{-11}$ at $z=0.3+2i$, $s=3$, $N=15$.

### 3.2 Why the level-1/Epstein values do not bypass the problem

$E_1(iy,s)$ is computable in polylog time for every $y>0$: for
$y\ge1$ the Fourier–K-Bessel series in §0 converges exponentially, and for
$y<1$ use $E_1(iy,s)=E_1(i/y,s)$ (exact $S$-invariance).  The script
verifies both properties to $10^{-40}$.  The full lattice sum (3.3) at
$z=i/\sqrt N$ is therefore the polylog-computable level-1 value
$E_1(i\sqrt N,s)$.

But (3.2) shows that the primitive $\Gamma_0(N)$ value is a combination of
level-1 values with coefficients that are functions of the individual
primes.  Equivalently, the primitive sum differs from the full
factor-blind lattice sum by a correction supported on the multiples of $p$
and $q$ (leading terms at $d=p,q$).  The level-1/Epstein/Chowla–Selberg
side of the story computes only the factor-blind part.

A correction to the assignment's suggestion: $z=i/\sqrt N$ is *not* a CM
point (its stabilizer in $\mathrm{PSL}_2(\mathbb Z)$ is trivial unless
$N=1$).  It is the fixed point of the Fricke involution
$W_N z=-1/(Nz)$; the computability of the level-1 factors at the points
$hz$ comes from their heights and from $S$-invariance, not from
Chowla–Selberg.

### 3.3 The Fricke point: a two-term reduction (Verified)

At $z=i/\sqrt N$ we have $pz=i\sqrt{q/p}$, $qz=i\sqrt{p/q}$ and
$E_1(i\sqrt{q/p})=E_1(i\sqrt{p/q})$ by $S$-invariance, while
$Nz=i\sqrt N$.  Thus (3.2) collapses to
\[
\boxed{
E_\infty(i/\sqrt N,s)=\frac{1}{\prod_{\ell\mid N}(1-\ell^{-2s})}
\Big[E_1(i\sqrt N)(N^{-2s}+N^{-s})
-E_1(i\sqrt{q/p})(p^{-s}q^{-2s}+p^{-2s}q^{-s})\Big].} \tag{3.4}
\]
Both level-1 values are polylog-computable.  However the coefficients and
the second height involve $p/q$.  The script verifies (3.4) to
$3\cdot10^{-31}$ ($N=15$), $2\cdot10^{-22}$ ($N=35$), $4\cdot10^{-19}$
($N=55$), $3\cdot10^{-17}$ ($N=77$), and then inverts the single complex
value for $u=\sqrt{q/p}$: recovered $p,q$ exactly for $N=15,35,55,77$
(e.g.\ $u=1.29099444873581\mapsto p=3,q=5$; $u=1.48323969741913\mapsto
p=5,q=11$).

**Opening, precisely.**  The single primitive value
$E_\infty(i/\sqrt N,s)$ is factor-sufficient: one complex equation for the
one real unknown $u=\sqrt{q/p}$.  Computing it in polylog time would
factor $N$.  Every representation found for it, however, is either the
divergent/truncated primitive lattice sum or the combination (3.4) whose
coefficients require $p,q$.

---

## 4. The three proposed analytic representations

### 4.1 Theta / Mellin / Poisson / Ramanujan sums

Using $\varphi(m)=\sum_{r\mid m}\mu(r)m/r$,
\[
\sum_{N\mid m}\varphi(m)e^{-\pi m^2/X}
=\sum_{r\ge1}\mu(r)\frac{N}{\gcd(r,N)}
\sum_{k\ge1}k\,e^{-\pi r^2(N/\gcd(r,N))^2k^2/X}. \tag{4.1}
\]
Poisson summation in each inner theta sum produces a dual theta of
spacing $rN/(\gcd(r,N)\sqrt X)$; the Mellin transform in $X$ recovers
\[
F_N(s)=\sum_{N\mid c}\varphi(c)c^{-2s}
=\frac{\varphi(N)}{N^{2s}}\cdot
\frac{\zeta(2s-1)}{\zeta(2s)}\prod_{\ell\mid N}(1-\ell^{-2s})^{-1}.
\tag{4.2}
\]
The $r$-sum in (4.1) and the product in (4.2) are the same divisor/Euler
data: the terms with $r$ supported on $p,q$ carry the local information.
The theta function is factor-blind only at the level of the full lattice
sum; the primitivity restriction is exactly the divisor lattice of $N$.
No polylog evaluation emerges.

### 4.2 Approximate functional equation

There is no scalar approximate functional equation for
$D_N=\phi_{\infty\infty}/\phi_1$: the functional equation is the
$4\times4$ matrix identity, and every entry is $\phi_1D_N$ times elementary
factors, so a scalar FE would have to carry those factors.  The level is
$N$, so any AFE/stationary-phase evaluation at height $O(1)$ has analytic
conductor $\asymp N$ (standard truncation $\asymp N^{1/2}$ for level $N$);
at the special point the direct Dirichlet series is useless anyway
(verified truncation behavior, $N=15$):

| $s$ | $C=150$ | $750$ | $1500$ | $3000$ | $6000$ |
|---|---|---|---|---|---|
| $2$ | $1.7746\cdot10^{-4}$ | $1.7796\cdot10^{-4}$ | $1.7800\cdot10^{-4}$ | $1.7800\cdot10^{-4}$ | $1.7800\cdot10^{-4}$ |
| $1$ | $8.31\cdot10^{-2}$ | $1.231\cdot10^{-1}$ | $1.406\cdot10^{-1}$ | $1.581\cdot10^{-1}$ | $1.757\cdot10^{-1}$ |
| $i/\log N$ | $2.93\cdot10^{2}$ | $6.78\cdot10^{3}$ | $2.69\cdot10^{4}$ | $1.07\cdot10^{5}$ | $4.28\cdot10^{5}$ |
| $1+0.05i$ | $8.28\cdot10^{-2}$ | $1.221\cdot10^{-1}$ | $1.390\cdot10^{-1}$ | $1.558\cdot10^{-1}$ | $1.724\cdot10^{-1}$ |

At $s=2$ the partial sums converge; at $s=1$ they grow like $\log C$; at
$s=i/\log N$ they grow like $C^2/N$ (no decay at all, since
$|c^{-2s}|=1$).  The analytic continuation is the explicit Euler product
(4.2); the only non-elementary part is the product at $p,q$.

### 4.3 Selberg trace formula and short geodesics

For $t\ge3$, an element $\gamma\in\Gamma_0(N)$ with
$\operatorname{tr}\gamma=t$ exists iff $x^2-tx+1$ has a root mod $N$.
Taking $d=t-a$, $c=N$, $b=(ad-1)/N$ constructs
$\gamma=\begin{pmatrix}a&b\\N&d\end{pmatrix}\in\Gamma_0(N)$ with
determinant $1$ and trace $t$.  The congruence is solvable iff
\[
\chi_p(t^2-4)\ne-1\quad\text{and}\quad\chi_q(t^2-4)\ne-1,
\]
and the number of roots is
$\prod_{\ell=p,q}(1+\chi_\ell(t^2-4))$ (with $\chi_\ell(0)=0$).
The closed geodesic length is
$\ell(t)=2\log\frac{|t|+\sqrt{t^2-4}}{2}$.

Verified by brute force for $t=3,\dots,12$ (roots counted mod $N$ and
compared with the CRT character formula; all agree):

| $N$ | shortest hyperbolic trace | length | shortest geodesics |
|---|---|---|---|
| $15$ | $5$ | $3.1336$ | trace $5$ (2 roots mod $15$) |
| $21$ | $5$ | $3.1336$ | trace $5$ (1 root) |
| $35$ | $5$ | $3.1336$ | trace $5$ (2 roots) |
| $55$ | $3$ | $1.9248$ | trace $3$ (2 roots) |
| $97$ (prime) | $4$ | $2.6339$ | trace $4$ (2 roots) |
| $103$ (prime) | $6$ | $3.5255$ | trace $6$ (2 roots) |

Explicit matrices were constructed, e.g.\ for $N=15$, $t=5$:
$\gamma=\begin{pmatrix}7&-1\\15&-2\end{pmatrix}$,
$\det=1$, trace $5$, hyperbolic; for $N=55$, $t=3$:
$\gamma=\begin{pmatrix}9&-1\\55&-6\end{pmatrix}$.

The Jacobi symbol does not decide the criterion.  For the same $N$,
$\chi_p\chi_q=+1$ splits into $(+,+)$ and $(-,-)$:

* $N=35$: $t=15$, $\Delta=221$: $(+1,+1)$, present; $t=4$, $\Delta=12$:
  $(-1,-1)$, absent; both have Jacobi $+1$.
* $N=55$: $t=15$, $\Delta=221$: $(+1,+1)$, present; $t=6$, $\Delta=32$:
  $(-1,-1)$, absent; both Jacobi $+1$.
* $N=21$: $t=3$, $\Delta=5$, Jacobi $+1$, both nonresidue, absent (the
  classical Jacobi-$+1$-nonsquare hard case).

For $p=3$ there is a structural accident: $t^2-4\equiv t^2-1\pmod3$ is
never the nonzero residue $1$, so every present trace for $N=15,21$ has
$3\mid(t^2-4)$ (ramified); this is why the $(+,+)$ examples with Jacobi
$+1$ first appear at $p=5$.

**Interpretation (derived; standard trace formula).**  The hyperbolic
terms of the Selberg trace formula are
$\sum_{\{\gamma\}}\frac{\ell(\gamma)}{2\sinh(\ell(\gamma)/2)}g(\ell(\gamma))$;
a test function supported on $[0,\ell_0)$ sees exactly the conjugacy
classes of trace $t$ with $\ell(t)<\ell_0$, i.e.\ the small-trace counts
above.  So the geometric side of the trace formula is *literally* the
quadratic-residuosity predicate on the discriminants $t^2-4$.  The
spectral side involves the discrete Maaß spectrum of level $N$ and the
continuous term with $(\log\det\Phi)'$.  Evaluating either side in
polylog time is not known: the geometric side requires the splitting data,
and the spectral side requires the level-$N$ spectral data and
$\det\Phi$, which by §2 is factoring-equivalent.  The trace formula is an
identity between two hard objects, not an algorithm.

---

## 5. Verdict: exact barrier and surviving opening

1. **Exact matrix and invariants (Derived/Verified).**  The full
   $4\times4$ $\Phi^{std}_N(s)$ is (1.1); trace (1.2), determinant (1.3),
   eigenvalues (1.4).  Every entry is $\phi_1D_N$ times elementary
   factors; $D_N$ is the ratio of the local Euler factors at $p$ and $q$.

2. **The barrier is evaluation of the local data, not the Gamma/Bessel
   analysis.**  $\phi_1$, $E_1(iy,s)$, and the level-1 Epstein sums are
   polylog-computable.  The primitive $\Gamma_0(N)$ object is a Möbius
   combination over $h\mid N$ with coefficients that require the divisors
   $p,q$; equivalently the primitive sum differs from a factor-blind full
   lattice sum by a series supported on multiples of $p,q$.  No theta,
   Poisson, Mellin, Ramanujan-sum, or AFE representation found here
   removes the divisor/Euler-factor data.

3. **Low-height determinant/trace are factoring-equivalent (Verified on
   the tested range).**  At $s=i/\log N$, $\operatorname{Tr}\Phi=4\phi_1D_N$
   and $\det\Phi$ is an explicit symmetric product; either value
   determines $p+q$ by Newton inversion of the explicit smooth map, with
   $O(\log N)$ bits of precision.  Factoring gives the value; evaluating
   the value gives the factorization.  Therefore a polynomial-time
   evaluation of the low-height determinant *would factor $N$*; unless
   factoring is in $P$, no factorization-blind polynomial-time method can
   compute it.

4. **The short-geodesic data is arithmetic, but computing it is QRP.**
   The trace-$t$ existence predicate is exactly "$\Delta_t=t^2-4$ is a QR
   mod both $p$ and $q$", i.e.\ the quadratic-residuosity predicate for
   the composite modulus $N$ (factoring trivially decides it; no
   polynomial-time algorithm is known, and we do not claim an equivalence
   to factoring).  A polytime algorithm for the short-geodesic counts, or
   for $\det\Phi$ at low height, would therefore either factor $N$ or
   solve QRP (which factoring decides); no such algorithm is exhibited.

5. **Surviving opening (a factoring-equivalent target, not a bypass).**
   The cleanest single target is the primitive Eisenstein value at the
   Fricke point, $E_\infty(i/\sqrt N,s)$.  It is factor-sufficient by
   (3.4) and the inversion above, and it is the only non-elementary
   ingredient in the decomposition.  Any genuinely new polylog algorithm
   for this value (equivalently, for the local product
   $\prod_{\ell\mid N}(1-\ell^{-2s})^{-1}$ together with
   $E_1(i\sqrt{q/p},s)$) would factor $N$.  All representations considered
   here reduce back to the same local Euler factors; the assignment's
   "low-height single-cusp scattering" is thus an exact reformulation of
   factoring, not a new route around it.

**Honest limitations.**  All identities in §1 and §3 are exact
(algebraic, with the stated numerical checks).  The factoring equivalence
in §2 and the Fricke inversion in §3.3 are numerically verified on
balanced semiprimes up to $\approx10^{17}$ and on $N=15,21,35,55,77$;
they are not proved as global statements (no Jacobian nonvanishing or
uniqueness theorem is supplied).  The QRP discussion assumes the standard
hardness of quadratic residuosity; no reduction to factoring is claimed.
The trace-formula interpretation in §4.3 is the standard one and is not
numerically re-derived here.  The non-squarefree case ($N$ not squarefree)
has a different cusp/Atkin–Lehner structure and is outside this note.

---

## 6. Reproduction

```
$ python3 checks/gamma0_scattering_analytic.py
python: 3.14.8 | mpmath: 1.4.1 | sympy: 1.14.0 | numpy: 2.5.4
...
exit 0, ~16 s
```

The script prints all checks quoted above: the symbolic tensor
verification, the symmetry/FE/determinant/trace/Fricke/entrywise errors
for $N=15,21,35,55$, the prime $2\times2$ controls, the independent
Dirichlet and off-diagonal lattice-sum checks, the Möbius decomposition
and unprimitivized identity, the Fricke-point two-term formula and
inversion, the low-height determinant/trace inversion and precision
scaling, the small-trace/geodesic tables and Jacobi examples, and the
Dirichlet-series truncation table.
