# Salié construction notes: the squarefree spectrum, signed fibres and orbit moments

4 December 2026. Scratch note (InterferenceInventor). Inputs: [[salie-soft-log-primary-frequencies]],
[[pooled-torus-reciprocal-quotient-obstruction]], [Nielsen notes](../papers/nielsen-interference-and-prefixes.md).
Finite controls: [checks/salie_construction_probe.py](../checks/salie_construction_probe.py)
(`python3 checks/salie_construction_probe.py`, CPython 3.14.8, stdlib, no seed;
$N\in\{15,21,35,143,105\}$). No polynomial-time evaluator was constructed.

## 0. The observable

For squarefree odd $N$ and **every** $t\in\mathbb Z/N$ put
$$\Sigma_N(t)=\sum_{x\in(\mathbb Z/N)^\times}J(x)e_N(t(x+x^{-1})),\qquad I_N(t)=|\Sigma_N(t)|^2/N,$$
$J=(\cdot/N)$, $e_N(z)=e^{2\pi iz/N}$. With $R=\{w\in(\mathbb Z/N)^\times:w^2=1\}$, $|R|=2^{\omega}$, the Hecke/Salié
identity (the identity derived in [[salie-soft-log-primary-frequencies]]) reads
$$\Sigma_N(t)=J(t)\,\tau_N\,E(t),\qquad E(t)=\sum_{w\in R}e_N(2tw),\qquad \tau_N=\sum_{a\ \mathrm{unit}}J(a)e_N(a).$$
Thus one way to evaluate the sum needs the CRT roots of unity, a nontrivial one of which splits a semiprime. This identity does not say that every statistic of those roots is hard to compute.

## 1. Structured tests (pursued): the complete spectrum of the intensity is explicit

**Theorem 1 (spectrum on all scales).** Let $N$ be squarefree odd. For $k\in\mathbb Z/N$ let
$R_N(k)=\sum_{t\bmod N}I_N(t)e_N(-kt)$. Then
$$R_N(k)=\prod_{p\mid N}\Big(-4+p\big(2[k\equiv0]+[k\equiv4]+[k\equiv-4]\big)\Big),$$
brackets modulo $p$. Equivalently $I_N(t)=N^{-1}\sum_k R_N(k)e_N(kt)$ on all of $\mathbb Z/N$.

*Proof.* For unit $x$, $e_N(z)=\prod_p e_p(zc_p)$ with $c_p=(N/p)^{-1}\bmod p$, and $J,x^{-1}$ factor over CRT, so
$\Sigma_N(t)=\prod_p\Sigma_p(tc_p)$ where $\Sigma_p(\tau)=\sum_{x\in\mathbb F_p^\times}\chi_p(x)e_p(\tau(x+x^{-1}))$.
At a prime the only roots of $1$ are $\pm1$, so $\Sigma_p(\tau)=\chi_p(\tau)G_p\cdot 2\cos(4\pi\tau/p)$ for
$\tau\ne0$ and $\Sigma_p(0)=0$; hence $I_p(\tau)=2+e_p(4\tau)+e_p(-4\tau)$ for $\tau\ne0$, $I_p(0)=0$, and
$R_p(\kappa)=2c_p(\kappa)+c_p(\kappa-4)+c_p(\kappa+4)$ with $c_p$ the Ramanujan sum ($c_p(z)=p-1$ if $z\equiv0$,
else $-1$). This is $-4+p(2[\kappa=0]+[\kappa=4]+[\kappa=-4])$. Finally
$\sum_{t\bmod N}\prod_p I_p(tc_p)e_N(-kt)=\prod_p\sum_{t_p}I_p(c_pt_p)e_p(-kc_pt_p)$, and $\tau=c_pt_p$ runs over
$\mathbb F_p$, so the slope cancels: $R_N(k)=\prod_pR_p(k)$. $\square$

(Checked against the defining sums for every $k$ at the five moduli.)

**Corollaries.**

1. *Unit scales.* $I_N(t)=\prod_p(2+2\cos(8\pi(tc_p\bmod p)/p))$ on units by [[salie-soft-log-primary-frequencies]]; on nonunits the actual squarefree intensity is zero.
2. *Exceptional frequencies.* A generic $k$, exceptional nowhere, gives $R_N(k)=(-4)^{\omega}$. Conversely the local factor has 2-adic valuation 2 at an ordinary residue, 1 at zero, and 0 at $\pm4$. So the value is generic exactly when $\gcd(k(k^2-16),N)=1$; its magnitude then gives $\omega$, not only its parity. No such $k$ exists when $3\mid N$. Exactly $3^\omega$ CRT frequencies are exceptional **everywhere**, distinct from the union exceptional somewhere. A mixed, fully exceptional $k$ gives product gcd $N$; one of $\gcd(k,N),\gcd(k-4,N),\gcd(k+4,N)$ splits it instead. For $N=35,k=10$ the product gcd is 35 but $\gcd(k,N)=5$.
3. *Total mass.* $\sum_t I_N(t)=R_N(0)=\prod_p(2p-4)=2^{\omega}\prod_p(p-2)$. For $N=pq$ this is
   $4(N-2(p+q)+4)$, so the plain average of the intensity over all scales determines $p+q$.
4. *All linear statistics.* For any weight $w$: $\sum_t w(t)I_N(t)=N^{-1}\sum_kR_N(k)\hat w(-k)$.

The mass and every coefficient have formulas given the primes. This is not a lower bound for computing them without the primes. Canonical statement: [[salie-squarefree-all-scale-spectrum]].

## 2. Signed information on the trace line (pursued): it is a quadratic-residuosity statistic

**Theorem 2.** For squarefree odd $N$ define $h(s)=\sum_{x\ \mathrm{unit},\,x+x^{-1}\equiv s}J(x)$. Then
$$h(s)=\prod_{p\mid N}\big(\chi_p(s+2)+\chi_p(s-2)\big),\qquad \Sigma_N(t)=\sum_{s\bmod N}h(s)e_N(ts).$$

*Proof.* The second identity is the definition of $\Sigma_N$ regrouped by the value of $x+x^{-1}$. For the first,
localize at $p$. If $D=s^2-4$ is a nonsquare the fibre is empty. If $D$ is a nonzero square the fibre is
$\{x_1,x_2\}$ with $x_1x_2=1$, so $\chi_p(x_1)=\chi_p(x_2)$, and $x_1\ne-1$ gives
$\chi_p(x_1)=\chi_p((x_1+1)^2/x_1)=\chi_p(s+2)$, while $\chi_p(s-2)=\chi_p((x_1-1)^2/x_1)=\chi_p(x_1)$. If $s=2$
the fibre is $\{1\}$ and both sides are $1$; if $s=-2$ it is $\{-1\}$ and both sides are $\chi_p(-1)$. $\square$

So, away from $s\equiv\pm2$ modulo some prime, $h(s)=2^{\omega}J(s+2)$ on $\{s:s^2-4$ is a square mod $N$\,} and
$0$ elsewhere. It vanishes on the publicly known set $J(s^2-4)=-1$ and is one unknown *quadratic-residuosity
bit* (times the public sign $J(s+2)$) on $J(s^2-4)=+1$. Evaluating the signed Salié sum is exactly computing a
Fourier statistic of the residuosity indicator; the repo's [[jacobi-twisted-torus-trace]] is the inert analogue
of the same fibre identity.

For $N=pq$ with $p,q$ distinct, deciding the support of $h$ on the regular chart is equivalent to ordinary quadratic residuosity on units. To test a unit $u$, put $s=2(1+u)/(1-u)$: then $s^2-4=16u/(1-u)^2$. If the denominator gives a proper gcd, both primes are known; if it vanishes modulo $N$, $u=1$. The reverse test uses $s^2-4$ directly. This is the Cayley change of coordinates in [[torus-trace-distinguishing-residuosity]]. Deciding support, producing a square root, and computing a Fourier sum of $h$ are different tasks. This argument does not reduce factoring to a residuosity decision oracle.

## 3. Absolute values at finite places

**Theorem 3.** Squarefree odd $N$, unit $t$. Then $E(t)$ is a unit of $\mathbb Z[\zeta_N]$. Consequently at every
finite place $v$, $|\Sigma_N(t)|_v=|\tau_N|_v$, and $\tau_N$ is public: $\tau_N=\sqrt N$ for $N\equiv1\bmod4$,
$i\sqrt N$ for $N\equiv3\bmod4$.

*Proof.* CRT gives $E(at)=\prod_p(\zeta_p^{b_p}+\zeta_p^{-b_p})$ with $b_p=2tc_pa_p$. In the norm from $\mathbb Q(\zeta_N)$, the factor at $p$ contributes its prime-field norm raised to $\varphi(N)/(p-1)$. That prime-field norm is
$$\prod_{b\in\mathbb F_p^\times}\zeta_p^{-b}(1+\zeta_p^{2b})=\Phi_p(-1)=1$$
since $p$ is odd, multiplication by 2 permutes the nonzero residues, and their sum is zero modulo $p$.
An algebraic integer of norm $1$ is a unit. $\square$

This only fixes the absolute value of each individual unit at a finite place. It says nothing about its residue or the valuation of a sum. For two primes there is also the factorization
$E(t)=\zeta_N^{2tu}(1+\zeta_N^{2t(1-u)})(1+\zeta_N^{-2t(1+u)})$: a product of two cyclotomic units, one from each
hidden prime subfield $\mathbb Q(\zeta_p),\mathbb Q(\zeta_q)$ of $\mathbb Q(\zeta_N)$. (Norms and the
factorization checked numerically.)

## 4. Algebraic (Galois) traces

**Theorem 4.** For unit $t$, $r,s\ge0$, $d=r+s$, with $R$ as in §0 and $G_d(z)=c_N(z)$ (Ramanujan sum) for even $d$,
$G_d(z)=J(z)\tau_N$ for odd $d$:
$$\sum_{a\ \mathrm{unit}}\Sigma_N(at)^r\overline{\Sigma_N(at)}^{\,s}=\tau_N^r\bar\tau_N^{\,s}
\sum_{(w_1,\dots,w_d)\in R^d}G_d\big(2(w_1+\dots+w_d)\big).$$
In particular $\sum_a|\Sigma_N(at)|^2=N\prod_p(2p-4)$ (degree $2$ determines $p+q$) and
$\sum_a\Sigma_N(at)=\tau_N^2J(2)\sum_{w\in R}J(w)$; for $N=pq$ the latter is
$\tau_N^2J(2)(1+J(-1))(1+J(u))$ with $J(u)=(\tfrac{-1}{q})$ for $u\equiv1\bmod p$.

*Proof.* Expand $E^d$, then $\sum_aJ(a)^de_N(az)$ equals $c_N(z)$ for even $d$ and $J(z)\tau_N$ for odd $d$
(CRT of the prime identities). $\square$

For $N=pq$ and $d<\min(p,q)$ the gcd of $2(A+Bu)$ with $N$ for $|A|+|B|\le d$ is decided by $A=\pm B$ (both if $A=B=0$). Degree two already contains $p+q$. The direct trace sums over $\varphi(N)$ units; the expansion does not exclude shorter algorithms. A higher-degree trace at a power of two recovers every prime on squarefree inputs: [[salie-single-power-moment-factoring]].

## 5. Other choices of summand

For unit coefficients $a,b$ the Salié identity gives a public zero if $(ab/N)=-1$. This observation does not evaluate the nonzero cases. No complexity result on other twists, partial traces or changes of characteristic was obtained here.

## 6. Scope and relation to the Gaussian branch

The direct Salié input has no prime word, in contrast to the Gaussian theta construction. Its signed fibres reduce on the regular chart to a residuosity predicate. Its unweighted intensity moments retain exact symmetric functions of the hidden primes. Neither fact supplies an evaluator for either branch.

Literature: Hecke's and Salié's identities are classical; multiplicativity of Kloosterman sums is classical.
I did not check whether the spectrum formula (Theorem 1) appears in the half-integral-weight Eisenstein
literature, where Salié sums arise as Fourier coefficients.
