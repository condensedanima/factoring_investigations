# Fixed-shell factor readout: where a factor branch can hide in the three-free sampler

No classical factorer with inverse-polylogarithmic success came out of the fixed-prefix three-square sampler, from coupling to the raw ideal proposal, or from the variants tried in §8. What is established:

1. **Lattice-point dichotomy (§2–3).** For every fixed number $s$ of constrained axes, an algebraic readout of the constrained coordinates that splits an odd $N$ with inverse-polylog probability under the law of *any* three-free or four-free diagonal shell whose residual weights satisfy the public hypothesis (W) of §3 already yields a deterministic polynomial-time splitting of $N$ by a bounded tree enumeration. The sampler is inessential for such readouts. This includes every Exact-Cover-style design with a fixed number of selectors, however large.
2. **The shell law has two public factors (§1).** A sample is a lattice point of a public axis-aligned ellipsoid-with-progressions, times a uniform point of a public ternary sphere. The only non-public randomness inside the sphere sampler is a content draw and a uniform ideal class.
3. **Thin spheres are the only place left for algebraic readouts (§4).** A degree-$d$ polynomial in all coordinates that uses the free squares is covered by the same dichotomy on every sphere with $r_3(n)\ge4d(p+1)\operatorname{polylog}$. For a balanced semiprime these are the residuals above about $N\cdot\operatorname{polylog}^2$. Below that the Bézout count is vacuous and a Linnik-type question at a *ramified* prime remains open (§4, "thin spheres").
4. **Non-algebraic readouts see three hidden structures, all small (§5):** content strata ($\approx1/p$), ambiguous classes ($\operatorname{polylog}/\sqrt n$), and line collisions at the ramified prime ($\approx1/(p+1)$).
5. **Structural reason (§7).** The one-free shell works because its factor branch is a two-element-per-prime hidden set selected by an *equality* on one coordinate. Three free squares impose only inequalities and classes modulo 8. Every hidden set reachable without the factorization is a large orbit, and on a large orbit the two-element structures have negligible mass.

Everything marked "proved" below is elementary (Schwartz–Zippel on product sets, Bézout on a cone). GRH enters only when the sampler's own weighting $r_3$ is compared with the uniform law (§3).

## 1. What the samplers actually output

Fix $s\ge1$, integers $a_i,q_i>0$, residues $r_i$ and a target $m\ge1$. Put
\[
 E(x)=\sum_{i=1}^sa_ix_i^2,\qquad
 P=\{x\in\mathbb Z^s:\ x_i\equiv r_i\pmod{q_i},\ E(x)\le m\},\qquad n(x)=m-E(x),
\]
and $S_n=\{y\in\mathbb Z^3:\ y_1^2+y_2^2+y_3^2=n\}$. The shell of [[fixed-prefix-three-square-shell]] is
$\mathcal S=\bigsqcup_{x\in P_3}\{x\}\times S_{n(x)}$ with $P_3=\{x\in P:\ n(x)\not\equiv7\pmod8\}$; its sampler is exactly uniform on $\mathcal S$ (GRH). The shell of [[diagonal-shell-four-unrestricted-coordinates]] is the same with $S_n$ replaced by the four-square shell and $P_3$ by $P$, for any $s$, unconditionally. In both cases a uniform sample $(x,y)$ satisfies
\[
 \Pr[x]=\frac{r(n(x))}{Z},\qquad Z=\sum_{x\in P_3}r(n(x)),\qquad
 \Pr[y\mid x]=\frac1{r(n(x))}\ \text{on}\ S_{n(x)},
\]
with $r=r_3$ or $r_4$.

*Residual weights.* Let $u(n)$ be $n$ with all powers of four removed and $h(n)$ its odd part. Then $r_3(n)=r_3(u(n))$ and, under quadratic Dirichlet GRH, [[$r_3(u)\asymp\sqrt u$ up to $\log^{\pm O(1)}$](2026-12-08-ternary-class-shell.md#success-and-bit-cost)]. Jacobi gives $r_4(n)=8\sigma(n)$ for odd $n$ and $r_4(n)=24\sigma(n/2^a)$ otherwise, so $8h(n)\le r_4(n)\le24h(n)(1+\log_2n)$ unconditionally.

*Geometry.* In lattice coordinates $x_i=r_i+q_it_i$,
\[
 E(x)=\sum_i\frac{m}{W_i^2}\Bigl(t_i+\frac{r_i}{q_i}\Bigr)^2,\qquad W_i=\frac{\sqrt{m/a_i}}{q_i},
\]
so $P$ is the set of integer points of an axis-aligned ellipsoid whose semi-axes, in lattice units, are the $W_i$. Since $x_i^2\bmod8$ depends only on $x_i\bmod4$, $n(x)\bmod8$ is constant on classes modulo $4$; hence $P_3$ is a union of at most $4^s$ sets $P\cap(\kappa+\Lambda')$, $\Lambda'=\prod_i\operatorname{lcm}(q_i,4)\mathbb Z$, each of the same shape with $q_i$ replaced by $\operatorname{lcm}(q_i,4)$.

*Inside the sphere sampler.* At a target $n$ the [raw ternary trial](2026-12-08-ternary-class-shell.md#mixing-square-divisors-without-listing-them) strips $4^a$, proposes a content $d$ with raw mass $\propto1/d$ subject to $d^2\mid n$, draws one **uniform** class of $\operatorname{Pic}(O_D)$ with $D\in\{-t,-4t\}$, $t=n/(4^ad^2)$, conjugates the public base point, applies a uniform Hurwitz unit and scales by $2^ad$. The base point search of Pollack–Schorn uses a public progression. The emptiness test of [[fixed-prefix-three-square-shell]] is deterministic. So a readout $g(x,y)$ of a sample is a readout of (i) a lattice point of a public set, drawn from a law within $\sqrt{u(n(x))}$-weighted distortion of uniform, and (ii) a uniform point of a public sphere. The prefix part is public randomness; the sphere part carries exactly one uniform class of a public class group plus a divisor test.

## 2. Lattice-point dichotomy for readouts of the constrained coordinates

**Lemma 1 (Schwartz–Zippel modulo a prime).** Let $p$ be prime, $d<p$, $G\in\mathbb Z[T_1,\dots,T_k]$ of total degree at most $d$ whose reduction modulo $p$ is nonzero, $S_i\subseteq\mathbb Z$ intervals of consecutive integers, and $J$ the set of variables that $G\bmod p$ depends on. Then
\[
 \#\Bigl\{t\in\prod_iS_i:\ G(t)\equiv0\pmod p\Bigr\}\ \le\ 2d\,\frac{\prod_{i\in J}|S_i|}{\min_{i\in J}\min(|S_i|,p)}.
\]
*Proof.* Induction on $|J|$; a nonzero constant gives no zero. Otherwise choose $k\in J$ minimizing $\min(|S_k|,p)$ and write $G=\sum_{j\le d_k}G_jT_k^j$ with $G_{d_k}\not\equiv0\pmod p$, $1\le d_k\le d<p$. For the values $t'$ of the other variables with $G(t',\cdot)\not\equiv0\pmod p$ the univariate polynomial has at most $d_k$ roots in $\mathbb Z/p$, hence at most $d_k\lceil|S_k|/p\rceil$ preimages in the interval $S_k$, and $d_k\lceil|S_k|/p\rceil\le2d_k|S_k|/\min(|S_k|,p)$. For the remaining values, the zero set of $G_{d_k}$, all of $S_k$ is allowed, and the induction hypothesis for $G_{d_k}$ (degree at most $d-d_k$, $J(G_{d_k})\subseteq J\setminus\{k\}$, and $\min_{J(G_{d_k})}\min(|S_i|,p)\ge\min(|S_k|,p)$) bounds their number after multiplication by the free coordinates. The two terms add to at most $2d\prod_{i\in J}|S_i|/\min_{J}\min(|S_i|,p)$. $\square$

**Theorem 1 (uniform law).** Let $s\ge1$, the data of §1, and assume $W:=\min_iW_i\ge\max(2,\sqrt s)$. Let $F\in\mathbb Z[X_1,\dots,X_s]$ have total degree at most $d<p$ and let $p$ be an odd prime not dividing some coefficient of $F$. Then
\[
 \#\{x\in P:\ p\mid F(x)\}\ \le\ C_s\,d\,\frac{|P|}{\min(2W+1,p)},\qquad C_s=2\bigl(\tfrac52\bigr)^ss^{s/2}.
\]
*Proof.* Each $x\in P$ has $t_i$ in an interval of length $2W_i$, a set $S_i$ of at most $2W_i+1$ consecutive integers. Substitute $X_i=r_i+q_iT_i$ and apply Lemma 1: at most $2d\prod_{i\in J}(2W_i+1)/\min(2W+1,p)$ zeros. Conversely the real box $|t_i+r_i/q_i|\le W_i/\sqrt s$ lies in the ellipsoid and each of its coordinate intervals, of length $2W_i/\sqrt s\ge2$, contains at least $W_i/\sqrt s$ integers. Hence $|P|\ge s^{-s/2}\prod_iW_i$ and the fraction of zeros is at most
\[
 2d\,s^{s/2}\prod_{i\in J}\frac{2W_i+1}{W_i}\cdot\frac{1}{\min(2W+1,p)}\cdot\prod_{i\notin J}\frac1{W_i}
 \ \le\ C_s\,d\,\frac{1}{\min(2W+1,p)},
\]
using $(2W_i+1)/W_i\le5/2$ and, when $J\ne[s]$, $\prod_{i\notin J}1/W_i\le1/2$. $\square$

The same holds for each coset $P\cap(\kappa+\Lambda')$ with its own $W$.

**Theorem 2 (enumeration).** Fix $s$ and $d$. There is a deterministic algorithm with inputs (the data of §1, $F$ of degree at most $d$, an odd $N$ all of whose prime factors exceed $d$, a real $T\ge\max(8,\sqrt s)$) that outputs a proper divisor of $N$ whenever
\[
 \#\{x\in P:\ 1<\gcd(F(x),N)<N\}\ >\ \omega(N)\,C_s\,d\,|P|\big/\min(2T+1,p_{\min}),
\]
$p_{\min}$ the least prime factor of $N$; otherwise it halts without one. It visits at most $(2T+1)^{s+1}$ nodes, each of polynomial bit cost.

*Proof.* Nodes are partial assignments $x_i=v_i$, $i\in I$, with $P_{I,v}=\{x\in P:\ x_i=v_i\ (i\in I)\}$, an ellipsoid in the free coordinates $J$ with budget $m'=m-\sum_{i\in I}a_iv_i^2$ and semi-axes $W_j$. If some $W_j<T$, the coordinate $x_j$ takes fewer than $2T+1$ values on $P_{I,v}$: branch on them. Otherwise call the node fat and compute $\gamma=\gcd(N,\ \text{coefficients of }F(v_I,X_J))$. If $1<\gamma<N$ output it. If $\gamma=N$ the node contains no mixed point. If $\gamma=1$ then $F(v_I,\cdot)\not\equiv0\pmod p$ for every $p\mid N$, and Theorem 1 (with $s\gets|J|$, $m\gets m'$) bounds $|Z_p\cap P_{I,v}|$ by $C_sd|P_{I,v}|/\min(2T+1,p)$. A mixed point lies in $Z_{p_1}$ or in $Z_p\setminus Z_{p_1}$ for the least prime $p_1\mid N$ and some $p\ne p_1$; so cleared fat nodes contain at most $\omega(N)C_sd|P|/\min(2T+1,p_{\min})$ mixed points. When $I=[s]$ evaluate $\gcd(F(v),N)$. The fat and terminal leaves partition $P$. $\square$

For a semiprime the prefactor is $2C_sd$. For $s=2$ (the five-variable case of [[fixed-prefix-three-square-shell]]) $C_2=25$ and the tree has at most $(2T+1)^3$ nodes.

**Corollary 3.** Let $L=1+\lceil\log_2(2+mN)\rceil$. For fixed $s,d$ and any $\delta\le1$: if a uniform point of a three-free or four-free shell has $1<\gcd(F(x),N)<N$ with probability at least $\delta$ under the uniform law on $P_3$ (or $P$), then $N$ is split deterministically in time $\operatorname{poly}(L)(2T+1)^{s+1}$, $T=\max(\max(8,\sqrt s),\,2\,\omega(N)C_sd/\delta)$, by Theorem 2; a smaller prime factor of $N$ is found by trial division up to $\max(d,T)$.

The bound has two regimes, and both are useless for a factorer. If $W\lep_{\min}$ the lattice points are separated modulo $p$ and the zero fraction is $O(1/W)$: a set of such density is enumerated. If $W\ggp_{\min}$ the lattice points equidistribute modulo $p$ and the fraction is $O(1/p_{\min})$: the generic loss, here proved for every polynomial readout. This is the precise content of "fixed, possibly enormous $s$": all constants are allowed to be astronomical, so no fixed-dimensional knapsack of selectors can host an algebraic factor branch. The Exact-Cover hardness of [[three-square-slack-np-complete]] needs $s\gtrsim\log N$ precisely because $C_s$ and $(2T+1)^s$ are then superpolynomial.

## 3. The sampler's own law: hypothesis (W)

The sampler draws $x$ with weights $r(n(x))$, not uniformly. The transfer needs one public hypothesis. Write $\rho(n)=u(n)$ (three squares) or $h(n)$ (four squares), so that $r(n)\asymp\sqrt{\rho(n)}$ within $\log^{O(1)}$ (GRH for three squares, Jacobi for four).

**(W)** With $m^*=\max_{x\in P}\rho(n(x))$: at least half of the points of $P$ satisfy $\rho(n(x))\ge m^*/L^{K}$.

**Proposition 4.** Assume (W) for each coset of $P_3$ (or for $P$) and GRH in the three-square case. If the shell law gives a mixed value of $\gcd(F(x),N)$ with probability at least $\delta$, then some coset $P'$ has $|M_F\cap P'|/|P'|\ge\delta/(2^{s+1}L^{K'})$ for a fixed $K'=K+O(1)$, and Theorem 2 with $T=\max(\max(8,\sqrt s),\,2^{s+2}\omega(N)C_sdL^{K'}/\delta)$ splits $N$.

*Proof.* On a single coset $P'$, $Z'\ge(|P'|/2)\min_Gr\ge|P'|\max_{P'}r/(2L^{K'})$, so the mixed mass of $P'$ is at most $2L^{K'}|M_F\cap P'|/|P'|$. Summing over the at most $4^s$ cosets gives $\sum_{P'}|M_F\cap P'|/|P'|\ge\delta/(2L^{K'})$. $\square$

*Status of (W).* It is a statement about public data and fails only if most lattice points of the ellipsoid have a residual whose reduced norm is a polylogarithmically small fraction of the largest one. Two mechanisms exist.

*Small residual.* The following is proved. Fix all coordinates but the thinnest one; the residual then lies in $[0,\Delta]$ on at most two intervals of total length at most $2W_{\min}\sqrt{\Delta/m}$, hence
\[
 \#\{x\in P:\ n(x)\le\Delta\}\ \le\ \bigl(\tfrac52\bigr)^ss^{s/2}|P|\Bigl(\sqrt{\Delta/m}+\frac1{W_{\min}}\Bigr).
\]
With $\Delta=m^*/L^{2K}$ and $W_{\min}\ge T$ this is negligible whenever $m^*\ge m/L^{O(1)}$; in general it bounds the layer by its true depth.

*Powers of four.* A residual $4^au$ with $u\le U$ and $a\ge1$ is a non-forced multiple of four. Call $k_0$ the largest $k$ with $E(x)\equiv E(r)\pmod{4^k}$ for all $x$ of the progression; it is determined by $v_2(a_iq_i^2)$ and $v_2(2a_ir_iq_i)$. Powers up to $4^{k_0}$ are spurious: dividing $m$, the $a_i$ and the lattice by $4^{k_0}$ gives an equivalent shell and leaves $\rho$ unchanged. For $k>k_0$ the set $\{x:4^k\mid n(x)\}$ is a union of cosets of $2^{k+1}\Lambda$, because $n(x+2^{k+1}v)\equiv n(x)\pmod{2^{2k+2}}$, and its density is that of the quadratic congruence $E\equiv m\pmod{4^k}$ in the classes $t\bmod2^{k+1}$. A coordinate that is not degenerate beyond $k_0$ makes this a genuine quadratic congruence $2^{e}\alpha(t-c)^2\equiv\beta$ with $\alpha$ odd and $2k-e$ large; counting its solutions modulo $2^{k+1}$ (none for odd valuation of $\beta$, two for $\beta\equiv0$, otherwise four lifts of the four square roots of the reduced unit) should give a density $C_s2^{-(k-k_0)}$. Combined with the layer bound for the cofactor condition $n/4^k\le U$ this would yield $O(L\sqrt{U/m^*}+L/W_{\min})$ for the fraction of such points, which is what (W) needs. **This 2-adic density count for shifted diagonal forms is not carried out here.** It is verified for the full lattice: in dimensions $s\ge3$ the points with $n=4^au$, $a\ge1$, $u\le U$ number at most $\tfrac L2U\cdot\max_{e\le m}r_s(e)$, which is $O(LU/m)$ times the volume by $r_3\ll\sqrt e\log^3$, $r_4\le8e(1+\log e)$ and $r_s(e)\ll e^{s/2-1+\epsilon}$ for $s\ge5$; in dimension $2$ one has $\sum_{u\le U}r_2(m-4^au)\ll L(U\log^2m+\sqrt m\log m)$ by the divisor bound, which suffices when $|P|\gg\sqrt m$. The coarse-lattice case in dimension $2$ is the only technical gap between Theorem 2 and the sampler's true law.

For the four-free sampler the same discussion holds with $4^a$ replaced by $2^a$.

## 4. Polynomial readouts that use the free coordinates

Let now $F\in\mathbb Z[X,Y]$ have total degree at most $d$ and let $p>d$ be an odd prime.

**Proposition 5 (Bézout on the cone and on the quadric).** Let $Q=Y_1^2+Y_2^2+Y_3^2$ and $G\in\mathbb F_p[Y]$ of degree at most $d$.
 (a) If $Q\nmid G$ then $G$ vanishes on at most $2d(p+1)$ points of the cone $\{Q=0\}$.
 (b) If $n\ne0$ and $Q-n\nmid G$ then $G$ vanishes on at most $4d(p+1)$ points of the quadric $\{Q=n\}$.

*Proof.* The cone is the union of its $p+1$ lines through the origin, each with $p$ points; a nondegenerate quadratic form in three variables is irreducible, so its affine cone has ideal $(Q)$. The $j$-th homogeneous part of $G$ restricts to the pullback of a section of $\mathcal O(j)$ on the base conic, and $G$ vanishes on a whole line iff all these sections vanish at that line. Unless all vanish, at most $d$ lines are contained in $\{G=0\}$, contributing at most $dp$ points; on each remaining line $G$ is a nonzero univariate polynomial of degree at most $d$. For (b), the projective quadric is $\mathbb P^1\times\mathbb P^1$, every projective line on it meets infinity in one point and has $p$ affine points, and $G$ restricts to a section of $\mathcal O(d,d)$: unless it vanishes on the quadric, at most $d$ lines of each ruling are contained in its zero set, and each other line contributes at most $d$ points since $p>d$. $\square$

**Corollary 6 (thin spheres).** Fix $x$ and let $R_x=F(x,Y)\bmod(|Y|^2-n(x))$ (reduce the powers of $Y_3$), with integer coefficients $\rho_j(X)$ of degree at most $2d$ in $X$. If some $\rho_j(x)\not\equiv0\pmod p$, then $F(x,y)\equiv0\pmod p$ for at most $4d(p+1)\,\tau(n(x))$ points $y\in S_{n(x)}$ whose content times its power of two is prime to $p$. Consequently, for a uniform point of the sphere,
\[
 \Pr_y\bigl[p\mid F(x,y)\bigr]\ \le\ \operatorname{polylog}\Bigl(\frac{4d(p+1)}{r_3(n(x))}+\frac1p\Bigr)
\]
unless all $\rho_j(x)\equiv0\pmod p$.

*Proof.* Write $y=ey'$ with $e$ the content times $2^a$ and $y'$ primitive of norm $n'=n/e^2$. For $p\nmid e$, Proposition 5 applied to $R_x(eY')$ shows: either its remainder modulo $|Y'|^2-n'$ (respectively $|Y'|^2$ when $p\mid n'$) is zero in $\mathbb F_p[Y]$, or at most $4d(p+1)$ points of the reduced primitive sphere of that content are zeros. In the first case the invertible substitution $Y=eY'$ gives $R_x\equiv0\pmod{|Y|^2-n(x)}$ in $\mathbb F_p[Y]$, that is, all $\rho_j(x)\equiv0\pmod p$; so the alternative is a condition on $x$ alone, independent of the content. Contents with $p\mid e$ need $p^2\mid n(x)$; their total normalized mass is $O(\operatorname{polylog}/p)$ by the $1/d$ raw mass of the content draw and $r_3(n/p^2)\ll r_3^{*}(n)\operatorname{polylog}/p$. The content strata have normalized masses proportional to $r_3(n')/d$, so the zero mass is at most $\sum_d4d(p+1)/d\le4d(p+1)L^2$ against a total mass at least $r_3(n(x))$. $\square$

**Corollary 7.** Let $p_{\max}$ be the largest prime factor of $N$ and define the **thin-sphere set**
\[
 \mathcal T=\{x\in P:\ r_3(n(x))<4d(p_{\max}+1)L^{K''}\}.
\]
Under (W) and GRH, a polynomial readout $F(x,y)$ of total degree at most $d$ of a three-free shell point satisfies
\[
 \Pr\bigl[1<\gcd(F(x,y),N)<N\bigr]\ \le\ \omega(N)^2\Bigl(\operatorname{polylog}\,\frac{|\mathcal L|}{|P|}+\operatorname{polylog}\,\frac{4dC_s}{\min(2W+1,p_{\min})}+\frac{\operatorname{polylog}}{L^{K''}}+\operatorname{polylog}\,\frac{|\mathcal T|}{|P|}+\frac{\operatorname{polylog}}{p_{\min}}\Bigr),
\]
where $\mathcal L$ is the set of terminal leaves of Theorem 2 applied to $\Phi=\sum_j\rho_j^2$ (degree $4d$). If $\Phi\equiv0\pmod p$ identically, the gcd of its coefficients with $N$ is public.

*Proof.* A mixed point lies in $Z_p\setminus Z_{p'}$ for some $p\ne p'$. Fix $x\notin\mathcal T$. If all $\rho_j(x)\equiv0\pmod p$, the point $x$ lies in the zero set of $\Phi\bmod p$, whose shell mass is bounded by Proposition 4 and Theorem 1; otherwise Corollary 6 bounds $\Pr_y[p\mid F(x,y)]$ by $\operatorname{polylog}/L^{K''}+\operatorname{polylog}/p$. For $x\in\mathcal T$ the mass is at most $2L^{K'}|\mathcal T|\,4d(p_{\max}+1)L^{K''}/(|P|\sqrt{m^*})$, and $\sqrt{m^*}\gg4d(p_{\max}+1)L^{K''}$ whenever $P\setminus\mathcal T\ne\emptyset$. $\square$

So a polynomial readout of the whole point is covered by the deterministic enumeration as soon as all but a $1/\operatorname{polylog}$ fraction of the prefixes have $r_3(n(x))\ge4d(p_{\max}+1)\operatorname{polylog}$. For a balanced semiprime $N=p^2$ we have $r_3(n)\approx\sqrt n/\operatorname{polylog}$, so $\mathcal T$ consists of the residuals below about $N\cdot\operatorname{polylog}^2$. Above that, no Linnik-type input is needed: Proposition 5 counts zeros on *all* points of the cone, so no equidistribution hypothesis enters.

### The remaining problem: thin spheres

**Open (thin-sphere concentration).** Let $N=pq$. Is there a polynomial $G$ of $\operatorname{polylog}$ degree, computable from $N$, a line $\mathbb F_p\alpha$ of the cone and a $\delta=1/\operatorname{polylog}$ such that at least $\delta r_3(N)$ points of $S_N$ reduce into that line? A linear form vanishes modulo $p$ on at most two line classes, so this is exactly the maximum occupancy of a line class at a ramified prime. The main term of the mass formula with a congruence condition is the same for every line: the local density of the condition "$y\bmod p\in\mathbb F_p\alpha$" is $1/(p+1)$, because each nonzero point of the cone lifts to exactly $p^{2}$ solutions per level modulo $p^{j+1}$. The cuspidal error for the weight-$3/2$ theta series of level $p^2$ is $\ll n^{1/4+\epsilon}$ with a level-dependent constant [INFERENCE: standard coefficient bound, level dependence not checked], against a main term $\sqrt n/(p\log^C)$; for $n\approx N\approx p^2$ the two are of the same size. The Linnik results cited in [shell-to-factor](2026-12-08-shell-to-factor.md#primary-sources-and-checks) assume a **split** prime coprime to the target and a threshold $q\le d^{1/4-\nu}$; neither applies at the ramified prime. Heuristically the primitive points of $S_N$ behave like $\sqrt N$ random points of the cone, in which case the occupancy of each of the $p+1$ lines is Poisson with mean $\sqrt N/p\approx1$ and no line supports a polylog-dense fraction.

A positive answer would give a factor branch of the three-free sampler (the shell with a constant prefix and target $N$, readout $\gcd(G(y),N)$) that is not a deterministic factorer. I expect a negative answer but cannot prove it.

## 5. Non-algebraic readouts of a uniform sphere point

All probabilities are for a uniform point of $S_n$ and up to $\operatorname{polylog}$.

*Content.* A proper value of $\gcd(y_1,y_2,y_3,N)$ needs a content $d$ with $d^2\mid n$ and $\gcd(d,N)\notin\{1,N\}$. The content draw proposes factored $d$ with raw mass $\propto1/d$ and the test $d^2\mid n$ passes for $d=p$ with probability $\approx1/p$. This is the generic loss; it is intrinsic to any divisor test with a factor-free source.

*Ambiguous classes.* The class of a point is a poly-time function of it (intertwine with the public base point by $y+v$, intersect $\mathbb Q[v]$ with the Hurwitz multiple, reduce). A uniform class is ambiguous with probability $|\operatorname{Cl}(D)[2]|/h(D)\le\operatorname{polylog}\cdot2^{\omega(N)}/\sqrt{|D|}$ under GRH, and for $D=-4N$ three of the four ambiguous classes of [[theta-bit-genus-generation]] are public anyway. Orders of larger conductor do not help: by the ring class formula and the conductor description of ambiguous classes, passing from $D_1$ to $D_1f^2$ ($f$ odd, coprime) multiplies the 2-torsion density by at most $\prod_{r\mid f}2/(r-1)\le1$ [derivation sketch]. Beyond this, uniform classes are generic elements of an abelian group: in the generic-group model a $T$-step algorithm finds a nontrivial 2-torsion element with probability $O(T\,|\operatorname{Cl}[2]|/h)$, and the best non-generic class-group algorithms are subexponential [INFERENCE: standard, not verified here].

*Lines at the ramified prime.* For $p\mid n$ with $p^2\nmid n$, every point of $S_n$ reduces to the cone modulo $p$. If $y=qvq^{-1}$ with $q$ generating $HI$, $[I]$ prime to $p$, then locally $q_p=u_pa_p$ with $a_p\in K_p^\times$ and $u_p\in\mathrm{GL}_2(\mathbb Z_p)$, so the line of $y$ is the image of the line of $v$ under $u_p$: a uniform point gives a line whose distribution over $\mathbb P^1(\mathbb F_p)$ is the only hidden datum, exactly as a norm-$N$ quaternion gives independent lines at $p$ and $q$ in [shell-to-factor](2026-12-08-shell-to-factor.md#two-possible-locations-for-a-cancellation). Two independent points have $\gcd(y\times y',N)$ proper with probability $\sum_{\text{lines}}(\text{occupancy})^2\cdot(1-\text{the same at }q)\approx1/(p+1)$; one point gives a proper $\gcd(y_i,N)$ with probability $\approx2/(p+1)$ for $p\equiv1\pmod4$ and $0$ for $p\equiv3\pmod4$ (a zero coordinate forces $y_j^2+y_3^2\equiv0$). The backtracking obstruction recorded there applies verbatim: refreshing one end cannot move the line at one prime only.

*What is left.* The Jacobi symbol of the norm of a representing ideal reveals $\chi_p\chi_q$, one residuosity bit, not a factor. Multiplication of classes, descent along conductors, and the Linnik moves between spheres at public split primes are public operations on generic elements.

## 6. The raw ideal proposal as a statistician

The proposal of [[aligned-ideal-class-proposal]] has, for every discriminant $|D|\le Y$, success probability exactly $h(D)\,\kappa P_Y/(18(L+1)ZY)$ and conditional law uniform on classes. Its observable statistics are: this success rate; the number of $\gcd$-rejections in the coprime draw, with mean $\delta/\varphi(\delta)$; the primality coin, with the public parameter $P_Y$ (computable to the required accuracy from $\pi(Y)\sim\operatorname{li}(Y)$); and the class itself. Apart from the class, the only quantity depending on the input is $h(D)/\sqrt{|D|}\propto L(1,\chi_D)$.

The exact comparability across discriminants therefore measures $L(1,\chi_{D})$ for public $D$, to relative accuracy $T^{-1/2}$ in $T$ trials. For $D=-4N$ and $D=-4kN$ at public multipliers $k$ this is the same information as the class number. I know of no reduction from $L(1,\chi_{-4N})$, or from $h(-4N)$ exactly, to a factor of a semiprime [INFERENCE: literature, not verified]. The only class-number factoring reduction I am aware of uses the genus number $2^{\omega(N)-1}$ and needs $O(\log\log N)$ prime factors ([Kirschmer–Voight, Prop. 5.8](2026-12-08-fixed-form-shells.md)). Rédei's symbols, which the 2-rank structure does encode, are quadratic-residuosity bits of $(p/q)$ type. Coupling the shell to a "global statistic" of the raw sampler adds nothing not already public or already covered by §5.

## 7. The structural cross-over

The one-free shell of [[one-free-coordinate-shell-factors]] is $\{x:\ x^2\equiv1\pmod{N^2},\ |x|\le2N^2\}$ times four-square fibers. Its constrained coordinates are *multiples of N*; the congruence $x^2\equiv1\pmod{N^2}$ is forced on the single free coordinate by the equation itself. The prefix set has $2^{\omega}$ classes of size at most five, each with the same number of lifts up to $\log$: the shell is a *uniform sample of the 2-torsion of $(\mathbb Z/N^2)^\times$*, a hidden set with one independent bit per prime, and $\gcd(x-1,N)$ reads the bit pattern. The same mechanism underlies the Gaussian circle $x_1^2+x_2^2=N$: its four points up to units are $\pi_1^{\pm}\pi_2^{\pm}$, two independent sign choices, and two independent uniform points split $N=pq$ with probability $1/2$ by $\gcd(|z_1-z_2|^2,N)$ ($3/4$ for three primes); two independent uniform points of $S_N$ split with probability $\approx1/p$.

Why the three-free sampler cannot host this:

* Equality versus inequality.* Free squares only say "the residual is nonnegative and not $7\bmod8$". They can exclude a class modulo $8$ and cut by the real place; they cannot pin the residual. A hidden set defined by a quadratic congruence at an odd modulus is not expressible by linear classes, inequalities and dyadic classes. In fixed dimension the latter are enumerable: Theorem 2 is the quantitative form. Transposing the one-free construction to $N^2\sum_{i\le4}w_i^2+|y|^2=4N^4+1$ leaves $|y|^2\equiv1\pmod{N^2}$, a smooth variety with $\asymp N^2$ points in the ball and no sign pattern: the ternary norm does not factor.

* Commutative versus noncommutative hidden sets.* A uniform norm-$N$ quaternion gives a pair of lines, $p+1$ choices at each prime; a uniform point of $S_N$ gives a line of the cone, again $p+1$ choices; a uniform Gaussian integer of norm $N$ gives a sign, two choices. The one-free shell and the circle live in the two-choice world. In the two-choice world the orbit has size $O(1)$ and uniform sampling **is** factoring ([Lebowitz–Lockard–Pomerance, §5](2026-12-08-shell-to-factor.md#primary-sources-and-checks) need the factorization of the prescribed norm); in the $(p+1)$-choice world uniform sampling is possible without the factorization precisely because public moves (Hecke operators at public primes, the class group acting through public prime ideals) are transitive on a large orbit. A transitive orbit has no public-move-reachable sub-orbit, and its two-element structures — 2-torsion, genus cosets, sign patterns — have mass $2^{\omega}/h\approx\operatorname{polylog}/\sqrt n$.

* Class number one versus large class number.* The circle's hidden set is the whole sphere because $h(-4)=1$. A ternary sphere whose orbit is small enough to be mostly "sign pattern" would need a small class number at a discriminant involving $N$; but $h(-4n)\gg n^{1/2-o(1)}$ unconditionally. The parallel fixed ternary form $G$ of [spinor-content-factor](2026-12-08-spinor-content-factor.md), whose $N^2$-shell consists entirely of factor-exposing points, has no free axis at all: it is a lattice condition on all three coordinates, which neither sampler supplies.

Hence the cross-over does not exist for the available samplers: a factor branch would have to be a thin-sphere concentration (§4) or a non-generic readout of uniform classes (§5), and neither is an algebraic or structural feature of the shell.

## 8. Constructions attempted and where each stops

1. *Fixed selectors, any number.* Covered by Theorem 2; reduces to deterministic factoring.
2. *Residual pinned to $Nk$ by coefficients $a_i\equiv0\pmod N$.* All residuals are $\equiv m\pmod N$; the sphere is $S_{Nk'}$ with content strata ($1/p$) and uniform classes (§5). Nothing new.
3. *Thin shell with a circle as prefix* ($s=2$, $m=N+n_0$, hoping the sampler returns a point of $x_1^2+x_2^2=N$). The disc has $\asymp N$ times more feasible prefixes with all admissible residuals; the circle has mass $O(1/N)$. The mod-8 filter passes a union of cosets modulo 4, never a level set.
4. *Dyadic equality at higher level.* The filter depends on $x\bmod4$ only; higher powers of two in the residual are fixed by the progression or vary on cosets, and square roots of unity modulo $2^k$ are public by Hensel. Two and infinity are the easy places; the reduction of [[three-square-slack-np-complete]] uses them at $\log N$ different scales, which needs $\log N$ coordinates.
5. *Conductor or multiplier to enlarge the 2-torsion density.* Never increases it (§5).
6. *Jacobi-restricted sampling of two genera.* One hidden residuosity bit.
7. *Emptiness oracle of the fixed-prefix sampler.* A deterministic poly-time function of public data.
8. *Linnik moves between spheres from a uniform start.* A public graph; lines at $p$ remain uniform.
9. *Huge residual to make the sphere dense.* Works against the construction: above $N\cdot\operatorname{polylog}^2$ polynomial readouts are covered by Corollary 7.

## 9. Bottlenecks

- **(W), the 2-adic density count.** Prove: for a shifted diagonal form $E$ on $\Lambda+r$ and a fat box, the fraction of lattice points with $u(m-E(x))\le U$ is $O_s(\sqrt{U/m^*}+1/W)$. Needed to turn Proposition 4 from conditional to unconditional (under GRH).
- **Thin-sphere concentration at a ramified prime.** The genuine open problem; a negative answer closes algebraic readouts, a positive one is a factor branch.
- **Non-generic readouts of uniform classes.** Equivalent to the classical question whether the class group of $\mathbb Q(\sqrt{-4N})$ leaks its discriminant to poly-time generic algorithms.

**Highest-information probes.** (i) A cheap experiment for the thin-sphere problem: for many $N=pq$ with $p\le100$ and $q$ up to $10^6$, compute the maximum line-class occupancy of $S_N$ modulo $p$ and compare with $r_3(N)/(p+1)$; a persistent ratio $1+o(1)$ on unit orbits supports the negative answer, a growing ratio would exhibit a mechanism. (ii) The 2-adic lemma in dimension two with a coarse lattice, the one case where the divisor bound loses $\sqrt m/L$.

## Session check (not saved; it supports no proof)

Python 3.14.8, standard library, in `/tmp`, not added to `checks/`. Full signed spheres $S_N$ for $N=505,1393,771,1313,5045,4369$: the number of points in each line class of the cone modulo the smaller prime is exactly constant on the orbits of the 24 Hurwitz units ($16$ on each of $6$ classes at $N=505$; $24$ on each of $8$ at $N=1393$; $24$ on $8$ classes and $16$ on $6$ at $N=1313$), which is the main term $r_3(N)/(p+1)$ up to a cuspidal fluctuation of the expected size $N^{1/4}$. The fraction of points with $p\mid y_i$ is $2/6,0,0,1/9,2/6,1/12$, i.e. $\approx2/(p+1)$ when $p\equiv1\pmod4$ and $0$ when $p\equiv3\pmod4$. In $20000$ independent pairs, $\gcd(y\times y',N)$ was a proper factor with fraction $0.17,0.12,0.25,0.074,0.17,0.057$ against $1/p=0.2,0.143,0.333,0.077,0.2,0.059$. On the circles $x_1^2+x_2^2=N$ with $N=65,505,17153$ exactly half of the ordered pairs of points give a proper $\gcd(|z_1-z_2|^2,N)$, and $3/4$ at $N=1105=5\cdot13\cdot17$. These are finite observations of the heuristics of §5 and §7, not evidence for or against the thin-sphere conjecture at the sizes where it matters.

The tree of Theorem 2 was also run on six brute-forced instances ($s=2,3$, $m\le10^5$, $T\in\{40,60,80\}$, readouts $x_1x_2-15$, $x_1x_2-155$, $x_1-7$, $x_1^2+x_2x_3-990$, moduli $15,21,35,155,1009\cdot1013$). The mixed counts $12309,16196,49581,4992,89775,34$ among $31417,31417,132451,20936,314197,31417$ points all stayed below the Theorem 2 thresholds ($6.3\cdot10^5$ to $4.4\cdot10^6$ for the small moduli, $25964$ for $1009\cdot1013$), as required; in the third instance every node was thin, so the tree enumerated and returned the factor $7$ from a terminal leaf.
