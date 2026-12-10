# Beyond the multiple-polynomial sieve: an exact model, three obstructions, and the one place the repo loses

Read-only investigation motivated by [the forked-pivot claim](../claims/forked-pivot-square-window-factorer.md), [the public-pivot note](2026-12-06-public-pivot-escape.md) and [Lee–Venkatesan](../papers/lee-venkatesan-rnfs.pdf). Nothing here is a claim. Statements marked *[script]* are reproduced by `checks/beyond_multiple_sieve.py` (CPython 3.14.8, standard library, 7 s). Everything else is derivation with its status marked. I did not pursue the quantum Shor/order side.

Notation: $D=\log N/\log\log N$, $W=D^{2/3}\log\log N$, $H=D^{1/3}\log\log N$, $L[t]=\exp((t+o(1))H)$, $d=\delta D^{1/3}$ the field degree, $V=L[\sigma]$ the box side.

## 1. Result 1: Coppersmith's constant is the exact infimum of a three-line accounting *[script]*

Model. $L[\eta]$ polynomials share one rational sieve over a box of side $L[\sigma]$. Rational bound $L[\beta]$, algebraic bound per polynomial $L[\beta']$, algebraic columns $D_c=\beta'+\eta$. The norm sizes are $W/\delta$ (rational) and $(1/\delta+\delta\sigma)W$ (algebraic), so one point is $L[-r]$-likely to pass the rational test and one (point, polynomial) is $L[-b]$-likely to pass the algebraic test, with

$$r=\frac{1}{3\delta\beta},\qquad b=\frac{\sigma\delta+1/\delta}{3\beta'}.$$

Work and supply: the sieve costs $L[2\sigma]$, linear algebra $L[2D_c]$, algebraic tests $L[2\sigma-r+\eta]$, and the hits number $L[2\sigma-r-b+\eta]$. Hence

$$C=\max\big(2\sigma,\ 2D_c,\ D_c+b+(r-\eta)^+\big),\qquad 2\sigma\ \ge\ D_c+r+b-\eta .\tag{1}$$

The term $(r-\eta)^+$ is the whole content of Coppersmith's modification: the rational sieve is paid once and shared by $\eta$ polynomials; the price is that the per-polynomial algebraic base shrinks to $\beta'=D_c-\eta$.

*Verification.* Bisection on $C$ with the best $\eta$ in closed form (the vertex of $(a+\eta)(b'-\eta)$, namely $\eta=r/2$) and a search over $\delta$:

| family | infimum of (1) | printed constant |
|---|---:|---:|
| one polynomial ($\eta=0$) | $1.922999427077$ | $(64/9)^{1/3}=1.922999427077$ |
| shared sieve | $1.901883611865$ | $((92+26\sqrt{13})/27)^{1/3}=1.901883611865$ |

At the shared-sieve optimum: $\delta=1.401753$, $D_c=\sigma=0.950942$, $\eta=0.125033$, $\beta'=0.825909$, $r=0.250065$, $b=0.825909$; all three terms of (1) are equal. The value $\eta=0.125033$ is exactly the difference the repo noticed between $\beta+r+b=2.0269$ and $1.901883$ in Lee–Venkatesan Remark 4.4. So that remark's printed inequality cannot be the cost of one algorithm, and (1) is the accounting that makes the printed constant true.

*Why Lee–Venkatesan Remark 2.7 misleads:* written as $2\sigma+\eta>\max(\beta,\beta'+\eta)+\text{loss}$ with cost $\max(\beta,\beta'+\eta)+\text{loss}$, it charges the full loss again after the pool has already removed $\eta$ of it. Under (1) the pool reduces the *per-relation* rational loss, not the box.

Sensitivity *[script]*: if the linear algebra were charged $L[cD_c]$, the infimum is $1.8595$ for every $c\le1.5$ and $1.901883$ at $c=2$. So at most $0.042$ of the constant is linear algebra; $1.8595$ is the pure relation cost of this model.

## 2. Result 2 (the actionable one): the repo pays for prescribed relations where free pool relations would do

In the forked-pivot architecture the private rows $a/1$ have all prime factors at most $Y_0=L[1/(2x)]=L[0.704]$, which is **below** the base $L[A]=L[0.92]$. So private rows need no pivots. Both pivot tiers serve the *main* rows: free relations in one main field whose rational side is allowed primes up to $L[R]$, $R=1.000$, and whose algebraic large ideals go through main trees. A prescribed relation is the most expensive kind: its cost grows with the demanded prime ($b(u)=(1/d+de)/(3B)$, $e=(u+c)/2$) and the two-tier terminal relaxation only reaches $1.9125$.

**Proposal (pool-main architecture).** Take the main rows from a Coppersmith pool instead: one rational environment $G$ of box side $L[\sigma]$, $L[\eta]$ polynomials conditional on $G$, rational and per-field algebraic bounds $L[D_c]$ and $L[\beta']$ with $\beta'=D_c-\eta$, both norms *entirely* smooth. No prime above the base occurs, so no pivot tier; no large ideal occurs, so no main tree. Add the $8D_0$ private rows unchanged.

At the optimum of (1):

| charge | coefficient |
|---|---:|
| rational sieve $2\sigma$; linear algebra $2D_c$; tests per relation $D_c+b+r/2$ | $1.901883$ (all three binding) |
| algebraic tests $2\sigma-r+\eta$ | $1.777$ |
| root reconstruction, per-field bound $2\beta'+\eta$ | $1.777$ |
| private rows $D_c+0.921$ | $1.872$ |

So for each $\epsilon>0$ the ledger closes at $1.901883+\epsilon$ under Dirichlet GRH, versus $1.921$ before reserves in the claim.

**Feasibility, not a relaxation.** (1) is the cost of an actual procedure, and the repo already owns its hardest analytic input: the forked tier's fixed-target supply uses III Lemma C.2 for $\mu=o(1)$. For free pool relations the mean hit count is $L[2\sigma-r-b+\eta]=L[D_c]$, so the large-mean form (III Lemma C.1) applies directly on a rational-good environment. Items still to prove: (i) concentration of the total count $Z$ and of the per-field counts that the column bound $D_0$ uses; (ii) the two-point law in the box $2\sigma=C$, where $d^2e>1.96$ must be rechecked at $\delta=1.4018$, $e=0.951$ ($d^2e=1.87$ — **this fails the stated guard $d^2e>1.96$**, see §6); (iii) all three terms bind at once, so reserves must move every parameter off the vertex together.

## 3. Obstruction A: automatic squares need total ramification, and degree $2$ is the only useful case

This kills the family that would delete the algebraic columns altogether.

**Lemma.** Let $h\in\mathbb{Z}[X]$ be monic irreducible of degree $g\ge2$, $\theta$ a root, $K=\mathbb{Q}(\theta)$, $N\ge2$ with $p>g$ for every prime $p\mid N$ (true on the repo's rough branch), and $\phi:\mathbb{Z}[\theta]\to\mathbb{Z}/N$ a ring homomorphism. Put $m=\phi(\theta)$. Suppose

$$N_{K/\mathbb{Q}}(x)\equiv\phi(x)^g\pmod N\qquad\text{for all }x\in\mathbb{Z}[\theta].$$

1. $h(X)\equiv(X-m)^g\pmod N$; i.e. $h=(X-m)^g+N\cdot j(X)$ with $j\in\mathbb{Z}[X]$, $\deg j<g$, $j\ne0$.
2. $\operatorname{disc}(h)=N^{g-1}\big(c(j)+N\,e(j)\big)$ with $c(j)=\pm g^g\prod_{i<j}(\rho_i-\rho_j)^2\ne0$ for the roots $\rho_i$ of $Y^g=-j(m)$. In particular $N^{g-1}\mid\operatorname{disc}(h)$.
3. Any exponent $k$ with $N_{K/\mathbb{Q}}(c)\equiv c^k\pmod N$ for all integers $c$ satisfies $g\equiv k\pmod{p-1}$ for every $p\mid N$; so automatic squares require even $g$.

*Proof.* For $t\in\mathbb{Z}$, $N(t+\theta)=(-1)^gh(-t)$ and $\phi(t+\theta)=t+m$, so $P(t):=(-1)^gh(-t)-(t+m)^g$ is a polynomial of degree $<g$ vanishing on all of $\mathbb{Z}$ mod $N$. Since $\gcd(g!,N)=1$, finite differences give $P\equiv0\pmod N$ coefficientwise, which is 1. (The hypothesis $p>g$ is needed: $t^p-t$ vanishes on $\mathbb{Z}/p$.) For 2, let $\Delta(\lambda)=\operatorname{disc}((X-m)^g+\lambda j(X))$, a polynomial in $\lambda$. For $\lambda\to0^+$ its roots are $m+\lambda^{1/g}\rho_i+O(\lambda^{2/g})$ with distinct $\rho_i$, so $\Delta(\lambda)=\lambda^{g-1}(c+O(\lambda^{1/g}))$ with $c=c(j)$. A polynomial in $\lambda$ that is $O(\lambda^{g-1+1/g})$ past $\lambda^{g-1}c$ is divisible by $\lambda^g$ there. For 3, take $x=c$ coprime to $N$ and a primitive root mod $p$. $\square$

*Consequences.* An even $g$ gives automatic squares with computable root $\phi(x)^{g/2}$; an odd $g$ gives odd powers only. For $g=2$ the lemma is the imaginary-quadratic ramified order ($\operatorname{disc}\doteq N$): the repo's sampler, window $\asymp\sqrt N$. For $g\ge4$ the order carries $N^{g-1}$ in its discriminant. Status of the window statement: rigorous that $|d_K|\ge N^{g-1}$ up to the index; **heuristic** that reduced labels are then of size $\sqrt{|d|}\ge N^{(g-1)/2}$ with the uniform-label smoothness cost $L[1/2,\sqrt{g-1}]$. The heuristic step is the usual one (label mass $\asymp1/\sqrt{|d|}$ per class, as proved in the repo only for imaginary quadratic orders). Either way the family does not go below the $\sqrt N$ window.

**Sharp correction of a tempting mistake.** One might replace the private descent by a sealed label that is $L[A]$-smooth. That is impossible: for a $\sqrt N$-sized label $u=\frac12\log N/(AH)$ and $u\log u\sim\frac{D^{1/3}}{3A}H$, a factor $D^{1/3}$ over the budget. The NFS norms are $W$-sized, the labels are $\log N$-sized; this is the whole reason pivots and trees exist.

## 4. Obstruction B: cross-field pooling of nonterminal roots

**Fact.** Let rows have parity coordinates in $\bigoplus_i\{\text{prime ideals of }K_i\}\oplus\{\text{rational primes}\}$. A relation found in $K_2$ cannot alter the coordinate of a prime $\mathfrak p_1$ of $K_1$.

The coordinate space is a direct sum, so this is a tautology; its content is that both natural escapes fail for structural reasons.

- *Rational transfer.* In $K_1$, $\mathfrak p_1=(\ell)\prod_{\mathfrak q\mid\ell,\ \mathfrak q\ne\mathfrak p_1}\mathfrak q^{-1}$. Exchanging $\mathfrak p_1$ for the rational $\ell$ costs a descent of every other prime above $\ell$ in the same field: the same tree.
- *Compositum transfer.* In $L=K_1K_2$ the primes above $\ell$ share primes of $L$, but $N_{L/K_1}$ of an element of $K_2$ is a power of it inside $K_2$ and carries no information about $K_1$.

An "explicit norm formula" $N_{K_i/\mathbb{Q}}(\gamma)=\ell\cdot v$ relates $K_i$ to $\mathbb{Q}$, not to another field. It is the rational pivot. Hence a nonterminal **algebraic** root can only be descended in the field that produced it, and a nonterminal **rational** prime can be removed in any field. The forked pivot is already the second statement; there is no third object. This is complete.

## 5. Obstruction C: sharing the algebraic test, and rational environments of degree $>1$

**C1 (dual of Coppersmith is worth $o(H)$).** Ring maps $\mathbb{Z}[\alpha]\to\mathbb{Z}/N$ are the roots of $f$ mod $N$, at most $d^{\omega(N)}$. For each, $N_{K/\mathbb{Q}}(a-b\alpha)$ is the same integer, so one algebraic test serves all of them. Mixing two of them in one congruence is illegal: the rational square must be $\prod_j(a_j-b_jm_{i_0})^{e_j}$ for the single map used to evaluate the algebraic root, so a relation with $m_i\ne m_{i_0}$ contributes the non-square $a-bm_i$. If the two maps differ by a $\mathbb{Z}$-automorphism of $\mathbb{Z}[\alpha]$, the relation is the same relation of the same field with element $\sigma(\gamma)$ and no column is saved. Gain $\le\omega(N)\log d=O(D^{1/3}\log\log N)=o(H)$. Rigorous.

**C2 (tower).** A "rational environment of degree $t>1$" is an order $E$ of degree $t$ with $\psi:\mathcal{O}_E\to\mathbb{Z}/N$ and $K=E(\alpha)$. Two algebraic sides, of log sizes about $t\log V$ and $dt\log V$ when the roots are small; the polynomial must still encode $N$. If $V\ll|m|$ the $E$-norm is $(V|m|)^t$ and the total is about $\log N$: the Dixon regime. If $V\gg|m|$ with monic $f$, the leading coefficient must carry $N^{1-1/t}$. For the even-polynomial case $f(X)=f_0(X^2)$ the two constraints $\eta+2d_0\mu\ge1$ and $\mu+(d_0+1)\eta\ge1$ give $\mu\approx1/(2d_0)$, $\eta\approx1/d_0$ and a total $\approx3\log N/d$: worse than $2\log N/d$. *Status: derivation in the generic profile model, consistent with the known conclusion that tower NFS does not help factoring; not checked case by case.*

## 6. Obstruction D: collision graphs are lower-order

Large-prime variations and "pooled relations" in the sense of relations carrying several non-terminal factors change nothing in the leading term.

- *Large primes up to $X^\theta$.* Each such prime raises the per-relation density by $\exp(\Theta(D^{1/3}\log\log N))$, a real $L[1]$-scale gain. But the pool has $\exp(\Theta(W))$ primes; with $L[\rho]$ relations the expected number of repeated primes is $\ll(kL[\rho])^2/\exp(\Theta(W))\to0$. Every large prime is then a column occurring once, no dependence can use the relation, and the usable count is $o(1)$ times the supply.
- *Large primes up to $L[\eta']$.* The weighted pool is $\sum_{B<p\le T}1/p=\log\log T-\log\log B=\log(\eta'/\beta)=O(1)$, and for $\Delta=\log p/\log B=O(1)$, $\log(\rho(u-\Delta)/\rho(u))=O(\log u)=O(\log\log N)$. The gain is $(\log N)^{O(1)}=L[o(1)]$.

The same two cases cover multi-large-prime relations ($k\le D^{1/3}$ of them, still $L[o(1)]$ in the second case, no collisions in the first). *Status: standard smoothness input (Dickman term-by-term, $\rho(u-\Delta)/\rho(u)=\exp(\Delta\log u+O(\Delta))$); the collision count is the birthday bound.* Consequence for the assignment's wording: "collision graphs" can reorganize a tree but cannot lower (1).

## 7. The wall behind all four

For one polynomial with a root mod $N$, $f(m)=kN\ne0$ forces $|f(m)|\ge N$ and $|f(m)|\lesssim\prod_i\max(|m|,|\alpha_i|)$, while the box norms are $X_r\approx Vm$ and $X_a\approx\prod_i\max(V,|\alpha_i|)$. Minimizing $\log(X_rX_a)$ over root profiles gives $(2/\delta+\delta\sigma)W$, attained when all roots have the size of $m$, $m\approx N^{1/d}$. Two constraints drive it: $\sum_i\max(\mu,r_i)\ge1$ and $\mu+\sum_i(d-i+1)r_i\ge1$ (enough coefficient boxes for a root mod $N$ to exist), with $\mu=\log m/W$, $r_i=\log|\alpha_i|/W$. *Heuristic (generic profiles); it is the same inequality as KeyBreak III Lemma 7.2.* So $C^3\ge64/9$ is the price of one polynomial encoding all of $N$, and §1 shows pooling recovers exactly $\eta=r/2$ of it and no more.

To go below $1.901883$ one needs at least one of: (a) a relation class with smaller total norm than §7 — contradicts §7 for every one-polynomial scheme and §5 for towers; (b) algebraic columns shared by distinct polynomials — impossible (§4) or worth $o(H)$ (§5 C1); (c) automatic squares — capped at $\sqrt N$ (§3); (d) cheaper large-prime cancellation — lower-order (§6); (e) linear algebra below $L[1.5D_c]$ — worth only up to $1.8595$. I found no classical mechanism satisfying any of these.

## 8. Best first probes

1. **§2 item (ii).** At the shared-sieve optimum $d^2e=\delta^2\sigma=1.87$, below the repo's guard $d^2e>1.96$ that makes the scalar error $(18-15d^2e)/(32d)$ negative. Either the guard is an artifact of the particular two-point estimate (re-derive at $d^2e=1.87$), or the pool-main optimum must move to $\delta\ge\sqrt{1.96/0.951}=1.436$ and lose part of the gain. This decides within an afternoon whether §2 is real.
2. **Run `checks/beyond_multiple_sieve.py`.** Any further pooling idea can be tested inside (1) in seconds; an idea that does not change the three terms of (1) cannot change the constant.

Files: `checks/beyond_multiple_sieve.py` (exact model and sensitivity), this note.
