# Generator-aware power windows around the common short exponent

Scope: positive replacements for the fixed scores that fail in [the weak window theorem](../claims/weak-power-window-test-recovers-order.md). I privilege the factoring-specific exponent $E=(N-1)/2$ over generic one-residue prediction. [Standalone control](../checks/generator_aware_power_window.py), CPython 3.14.8, stdlib, fixed seeds, 40 s; expected last line `ALL PASS`.

**Verdict.** No polylogarithmic-gap score is supplied. What stands is (1) a named decoder, *E-bisect*, that turns a weak **sign** statistic of short logarithms, averaged over fresh bases, into a factor; (2) two exact obstructions saying which generator-aware scores cannot feed it; (3) a finite scan of the remaining class with no signal. The existence of a feedable score is an open conjecture, stated as (S) below.

## 1. Why fixed scores fail, in one profile

Let $g$ run over uniform units and put $\Phi_T(v)=\mathbb{E}_g\,\mathbb{E}[T(N,g;g^v)]$. This *cross-base profile* is the only thing a shared-secret search can average.

* **Evenness (proved).** If $T$ does not depend on $g$, then $\Phi_T(v)=\Phi_T(-v)$, because $g\mapsto g^{-1}$ preserves the uniform measure. The same holds for scores with $T_{g^{-1}}(y^{-1})=T_g(y)$. Moreover $g^v$ is uniform on the subgroup of $v$-th powers, so $\Phi_T(v)$ depends on $v$ only through $(\gcd(v,p-1),\gcd(v,q-1))$. A fixed score has **no sign information at all**, at every scale. It can only show index-type steps such as parity.
* **Character-polynomial flatness (proved).** For squarefree odd $N$, units $a,b$ and $v\ge1$,
 $$\bigl|\mathbb{E}_g\,J(a g^v+b)\bigr|\le\prod_{\varrho\mid N}\frac{e_\varrho\sqrt\varrho}{\varrho-1},\qquad e_\varrho=\gcd(v,\varrho-1).$$
 The same bound holds for $J(y+g^k)$ and $J(y+g^E)$ with $e_\varrho=\gcd(v-k,\varrho-1)$, and for $J(yg^E+1)$ with $e_\varrho=\gcd(v+E,\varrho-1)$. Proof: the primes are independent, each image point of $g\mapsto g^v$ has $e_\varrho$ preimages, and a complete sum over the subgroup is an average of Jacobi sums of modulus $\sqrt\varrho$ (or $\pm1$). For a power shift the prefactor $J(g)^k$ averages to $0$ or $e_\varrho$ on each fiber. These are **complete** sums, so they do not lose force when $v\asymp\sqrt N$, unlike the incomplete-orbit bounds below.

Consequently a generator-aware score must (i) break inversion symmetry using $g$, (ii) avoid multiplicative characters of polynomials in the orbit point, and (iii) be nonconstant on at least $\epsilon B/2$ of the $2B$ points of a sign window (a score constant off $k$ points has sign contrast at most $2k/B$). Exact tables are the only known dense-enough object, and they cost $\sqrt{\cdot}$: Section 4.

## 2. Exact public data about the short logarithm

$N=pq$, $3<p<q\le2p$, $d=(p+q-2)/2$. All checked on five fixtures (S1).

* $E-d=\varphi(N)/2$, so $u^E\equiv u^d$ for every unit.
* With $D_0=\lceil\sqrt N\rceil-1$, the unknown $w=d-D_0$ lies in $[0,W]$, $W=\lfloor0.0607\sqrt N\rfloor+1$. This is the factoring-specific target: about $n/2-4$ bits, not the full order.
* $d\equiv E\pmod m$ for **every** $m\mid\varphi(N)/2$. Always modulo $2$; modulo $4$ iff $v_2(\varphi(N))\ge3$; modulo $3$ only when $3\mid\varphi(N)$ (false when both primes are $-1\bmod3$). Fixtures: $d=E\bmod2^3$ in one case, $d=E\bmod3^2$ in two.
* Order-density landscape (S2, exact on all $67072$ units of $257\cdot263$): $\displaystyle\kappa(k):=\Pr_g[\operatorname{ord}(g)\mid E-k]=\frac{\gcd(E-k,p-1)\gcd(E-k,q-1)}{\varphi(N)}$. It is $1$ at $k=d$, at most $(k-d)^2/\varphi(N)$ elsewhere, and has bumps of height about $h^2/\varphi(N)$ at $k\equiv E\bmod h$ for common factors $h$ of $p-1,q-1$. Those positions are public. In the fixture $h=30030$, $W=54619$, $\kappa(d+h)=0.00111$ and $\kappa(d+h+1)<10^{-6}$: the box holds at most two candidates of that class. This is the classical common-factor family, not new information.

**What is non-shiftable.** The secret $w$ is the same for every base, and $g^{E-D_0-t}=g^{w-t}$ reaches **negative** short logarithms publicly. A statistic may be useless base by base and still work after averaging over bases. A generic discrete-log instance has one target and no such average.

## 3. E-bisect: a decoder waiting for a sign score

**Hypothesis (S).** A randomized polynomial-time $T(N,g;\cdot)\in[-1,1]$, numbers $\epsilon\in(0,1]$ and $s\ge1$, such that for all integers $v$ with $s\le|v|\le W$,
 $$\operatorname{sgn}\Phi_T(v)=\operatorname{sgn}(v),\qquad |\Phi_T(v)|\ge\epsilon .$$

**Theorem (proved here).** Under (S) with $\epsilon,s$ polynomial in $\log N$, balanced semiprimes factor in randomized polynomial time, using $O(\epsilon^{-2}\log(20L)\cdot L)$ evaluations, $L=\log(W/s)/\log(20/19)$.

*Proof.* Keep $[a,b]\ni w$, initially $[0,W]$. While $b-a>4s$ draw $t\in[a+(b-a)/4,\,a+3(b-a)/4]$ and average $T(N,g_i;g_i^{E-D_0-t})$ over $m=\lceil2\epsilon^{-2}\log(20L)\rceil$ fresh units. A positive mean gives $[t-s,b]$, a negative one $[a,t+s]$. If $|w-t|\ge s$ the decision errs with probability at most $e^{-m\epsilon^2/2}$; if $|w-t|<s$ both outcomes keep $w$. Each step contracts the width by at most $0.95$, so there are at most $L$ steps and a union bound gives error $1/20$. Finish by testing $(D_0+w'+1)^2-N$ for a square on the at most $6s+1$ candidates. $\square$

Finite control (S3), $N=998651\cdot1375243$, $W=71089$, $w=15030$:

| sign statistic supplied | bases per threshold | trials | evaluations | thresholds |
|---|---:|---:|---:|---:|
| exact sign | 17 | 150/150 | 296 | 17.4 |
| sign flipped with probability $1/4$ | 68 | 150/150 | 1162 | 17.1 |
| only $10\%$ of bases answer, rest random | 1677 | 40/40 | 27670 | 16.5 |
| real predictor: 128-entry baby-step sign table | 1 | 1/1 | 5 | 5 |

The last row is an end-to-end run on a real instance (close primes near $10^9$, $w=11$), the only regime where a predictor is known. The oracle rows verify the decoder and its amplification, not a predictor.

**Why a new decoder.** The order theorem needs $H\gtrsim r/\operatorname{polylog}$. At $H=W$ its numerator bound is $J\ge2^{11}N/\epsilon^2$ (S6: $2.1\cdot10^{21}$ against $r\le6.9\cdot10^{11}$), so its extraction is brute force. Short logarithms need bisection.

## 4. Certificate barrier (S4)

One random giant step against a $t$-entry table per side accepts a short power of either sign with probability $2t/B$ (measured $0.00063,0.00055,0.00030,0.00070$ against $0.00049$ for $t=16$ to $1024$). A sign gap $\epsilon$ at range $B$ therefore needs about $\epsilon B/2$ entries: exponential at $B\asymp\sqrt N$. This is the baby-step/giant-step law for sign tests. By Section 1(iii) it applies to every score that is constant off an exactly decidable set.

## 5. The short-log scale is outside the standing obstructions

Stated ranges: [translated Jacobi](../claims/shor-coin-shifted-jacobi-obstruction.md) loses $\sqrt N\log(2r)/H$; the [rational-lift rules](nonlinear-orbit-power-windows.md) lose $N^{7/16+\epsilon}\log N$ at $A=B=L$, $H=\sqrt N$ (trivial); the [lifted-modulus readings](padic-power-window-round.md) keep a saving $N^{-c(\delta)}$, far above inverse polylog. So at widths $\sqrt N/16$ down to $N^{1/4}$ none of these bounds excludes an inverse-polylog gap for interval, carry or digit readings. This is the open regime. It is per base as well as cross-base.

**Classically evaluable quantum observables.** No new computation. [Rounded orbit sampling](../claims/rounded-orbit-fourier-sampler.md) and [sparse-fiber simulation](../claims/sparse-fiber-tested-fourier-simulation.md) make every measured-work statistic of the short-log circuit uniform on injective windows; the informative quantities are the coherences $K(j)$ of [the one-qubit circuit](../claims/short-log-one-qubit-coherences.md), which are not classically evaluable. Averaging does not change this.

## 6. Finite scan of the open class (S5)
Fixed scores `half size popc lowb jac jac1`: sign cells within $|z|\le2.94$ in 48 cells, as evenness predicts. `jac` gives the positive control for an index-type step: adjacent $z=+28.6,+7.1,-3.9,+21.6$ (parity composition of the cells) and sign cells exactly $0$.
Four moduli (40, 52, 52, 53 bits), 1024 or 768 random bases, 48 values per cell, paired by base. Cells: sign contrast on $[W/2,W]$ against its negative; the same on $[W/128,W/64]$; adjacent contrast $[W,3W/2]$ against $[W/2,W]$. Entries are $z$-scores.

Fixed scores `half size popc lowb jac jac1`: sign cells within $|z|\le2.94$ in 72 cells, as evenness predicts. `jac` gives the positive control for an index-type step: adjacent $z=+28.6,+7.1,-3.9,+21.6$ (parity composition of the cells) and sign cells exactly $0$.

Generator-aware scores: three character-polynomial ones (`jacg`$=J(y+g)$, `jacx`$=J(y+g^E)$, `jacE`$=J(yg^E+1)$) and five inversion-asymmetric non-character ones (`desc`$=[gy]_N<y$, `digit`$=(-1)^{\lfloor gy/N\rfloor}$, `step`$=([gy]_N-y)/N$, `descx`$=[yg^E]_N<y$, `popcx`$=$ popcount difference under $yg^E$).

* All 64 sign cells have $|z|\le2.88$.
* One of 96 cells exceeds $3$: `digit`, adjacent, $z=3.35$ at $N=42974413\cdot64588837$. At two other 52-bit moduli the same cell gives $+0.37$ and $+1.39$. It did not replicate and is not a sign cell.
* Resolution: a unit-variance score with a true sign gap above about $3/\sqrt{mk}\approx0.02$ would have shown in one cell. An inverse-linear gap at 50 bits is at that limit; an inverse-quadratic one ($4\cdot10^{-4}$) is **not reachable by this scan**.

## 7. Verified, proved, open

Verified by the control: identities of Section 2; the $\kappa$ formula; E-bisect under four oracle statistics; the $2t/B$ law; evenness on a full unit group; absence of signal above $2\%$ in the scanned class.

Proved here, not independently reviewed: evenness and index-type dependence; the complete-sum bound for affine and power-translated Jacobi scores; the E-bisect theorem; the density requirement.

Open:
* **(S)** for a single explicit arithmetic statistic. This is the conjecture the parent asked to be more than "there exists a predictor": it is now a precise property, $\operatorname{sgn}\Phi_T(v)=\operatorname{sgn}(v)$ for all $s\le|v|\le W$, of a named map.
* Whether any inversion-asymmetric carry or digit score has a *per-base* adjacent-window gap at $B\asymp\sqrt N$. Untested here; the scan averaged over bases, which a per-base signal need not survive.
* Whether cross-base profiles of polynomial-time generator-aware scores are always compositions of index types and certificate ranges.

## 8. First probes if this line continues

1. Per-base exact population gaps of `desc`, `digit`, `step` at widths $W$ and $W/8$ on three 52-bit moduli, against the $1/\sqrt{2W}$ benchmark. Cheap; it decides whether Section 5's open regime holds anything that cross-base averaging hides.
2. Search directly for a dense orientation-sensitive decidable set on short powers, since Sections 1 and 4 leave nothing else. Any hit must be checked against evenness, the complete-sum bound and the $2t/B$ law before it is believed.
