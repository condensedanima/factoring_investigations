# Exact prime slots: what is exact, what the one-sided structure cannot do alone, and one alternative decode

**Scope.** Inputs read in full: [[quadratic-additive-factor-threshold-szk]], [[cyclic-frobenius-square-subgroup-probe]], [[bounded-prime-factor-threshold-szk]], [[uniform-random-cyclic-frobenius-torsors]]. Also read: [[sporadic-frobenius-readouts-factor-semiprimes]], [[sporadic-singleton-readouts-full-factoring]], [[all-integer-nonadaptive-square-distance]], [[quadratic-additive-residue-labels]], [[factorization-bit-language-szk]], [[density-one-factor-threshold-szk]], the [character-to-factor log](2026-12-07-character-to-factor.md), the [Thorner–Zaman note](../papers/thorner-zaman-chebotarev.md), and, at the end of the branch, Main's [[semiprime-factor-predicates-perfect-zk]]. Not read: [[compact-prime-conductor-torsor]] and the two construction logs that claim cites.

**Method.** No script was run. Every statement is a derivation and carries one of three tags: **Established** (proved in this note), **Wall** (proved here; it blocks the route named next to it and only that route), **Not obtained**. Statements about Main's protocol are my reading of its claim text, not a verification.

## Summary

* One-sided tags are exactly sound on every seed for arbitrary support: a positive $t=z\sigma(z)\notin E^{\times2}$ implies a zero translation at a *selected* prime, for an empty, singleton or multi selector tuple alike.
* The detection probability at a zero-translation prime is exactly $1-2^{-\kappa}$ per $z$, never 1. No fixed unit is a universal positive (Claim D). In a noninteractive exact pair this is an irreducible defect; in Main's tag-commitment protocol it is only a completeness loss, which is why that protocol is not affected.
* The two-message coset test does not compose across leaves, and GM-style selection cannot be bound on a no input. These are walls for those two compositions only.
* Random torsors carry no public right-hand side; the additive channel has exact equality but no exact disjointness beyond degree 2.
* Alternative semiprime decode: the zero translation of the anchor row is unnecessary, any basis pair of rows works, and same-name selectors drop out by themselves. Since Main obtains zero rows unconditionally, this is an alternative, not an improvement.
* For three or more prime factors the absolute logs remain the known many-radical Chebotarev obstruction; soundness on every seed is not the problem.

## 1. Exact identities that hold on every seed

$R=\mathbb Z/N$ (odd, small primes removed), $A$ cyclic étale of rank $d=h^f$ with deck $\tau$, local translations $\psi(r)\in C_d$, $\sigma=\tau^{d/h}$. Selectors $D_1,\dots,D_s$, surviving set $I$. $E=A[\sqrt{D_1},\dots,\sqrt{D_s}]$, $W=E^{\times2}$, $z$ uniform in $A^\times$, $t=z\sigma(z)$, $w$ uniform in $E^\times$.

**(E1) Fixed $t$.** The pair $\big(\mathcal L(w^2),\mathcal L(t\,w^2)\big)$ is identical iff $t\in W$ and has disjoint supports iff $t\notin W$. Trivial.

**(E2) Exact one-sided law for every tuple.** For an empty, singleton or multi tuple alike,
$$\mathrm{TV}\big(\mathcal L(w^2),\mathcal L(w^2t)\big)=\Pr[t\notin W]=1-2^{-\kappa},\qquad \kappa=\sum_{r\in I,\ \psi(r)=0}\big(d-d/h\big).$$
*Proof.* Both laws are uniform on nested subgroups $W\subseteq K=W\cdot\{z\sigma(z)\}$, so the distance is $1-[K:W]^{-1}$. Also $\Pr[t\notin W]=1-[K:W]^{-1}$ because $\{z\sigma(z)\}/(\{z\sigma(z)\}\cap W)\cong K/W$. The index is $2^\kappa$ by [[cyclic-frobenius-square-subgroup-probe]]. $\square$

Consequences. (a) Soundness on every seed: $t\notin W\Rightarrow\exists r\in I$ with $\psi(r)=0$. The prime is not identified when the tuple is multi. (b) An empty tuple is identical. (c) The tag type $[t\notin W]$ is a deterministic function of the seed and of the hidden factorization, hence a consistent Boolean assignment. Two different $z$'s for one leaf are two independent bits: a construction using different $z$'s for the two rails of a bit has no Boolean assignment. (d) The detection probability of a monotone composition is multiplicative in the number of leaves that must be positive.

**(E3) Masked positives have hidden coset laws.** $t'=t\,w^2$ is uniform on $tW$. Given $t\notin W$ that coset is fixed by the hidden sign vector of $z$ at the zero-translation primes; given $t\in W$ it is $W$. Established.

**(E4) Degree 2 is the slack-free, two-sided case.** Let $D$ be a unit and $I_D$ the primes at which it is a square, $E=R[\sqrt D]$.

* For a scalar unit $u\in R^\times$: $u\in W\iff(u/r)=+1$ for every $r\in I_D$.
* For $v=x+y\sqrt D\in E^\times$ with norm $n=x^2-Dy^2$ and $t=v/\bar v$: $t\in W\iff(n/r)=+1$ for every $r\in I_D$.

*Proof.* At $r\notin I_D$ the algebra is $\mathbb F_{r^2}$. A base unit $u$ is a square there, and $\bar v=v^r$ gives $t=(v^{(1-r)/2})^2$. At $r\in I_D$ the algebra is $\mathbb F_r\times\mathbb F_r$: $u\mapsto(u,u)$, square iff $(u/r)=+1$; and $t\mapsto(v_0/v_1,v_1/v_0)$, square iff $(v_0/r)=(v_1/r)=+1$, i.e. $(n/r)=+1$. Odd prime powers reduce to residue fields by Hensel. $\square$

The first bullet with $(D,u)=(A,C')$ is the outer coset gate of [[semiprime-factor-predicates-perfect-zk]]: identical when the two Jacobi-negative units name the same prime, disjoint when they name opposite ones. The second bullet is the fixed-$(a,b)$ tag of [[quadratic-additive-residue-labels]], where $n=(a+x)^2-Db^2$.

## 2. Claim D: no fixed unit is a universal positive

**Claim D (Wall for deterministic leaves).** Take a cyclotomic-model input: $A$ an order in $K_0=\mathbb Q(\zeta_t)^{\ker\psi}$, $E=A[\sqrt{D_1},\dots,\sqrt{D_s}]$ an order in $F_0=K_0(\sqrt{D_1},\dots,\sqrt{D_s})$. Let $u\in E^\times$ be any fixed unit and $L$ the Galois closure of $F_0(\sqrt{\sigma u})$ over $\mathbb Q$. Then $u$ is a square in $E\otimes\mathbb F_r$ for every prime $r$ that splits completely in $L$, and all such primes have $\psi(r)=0$.

*Proof.* $E\otimes\mathbb F_r=\prod_{\mathfrak p\mid r}\mathbb F_{r^{f_\mathfrak p}}$ and $u$ is a square there iff every $\mathfrak p\mid r$ splits in $F_0(\sqrt u)$. This holds when $r$ splits completely in $L$. Since $\mathbb Q(\zeta_t)\subseteq K_0\subseteq L$, such an $r$ is $1\bmod t$, i.e. $\psi(r)=0$. $\square$

Hence the deterministic pair $\big(\mathcal L(w^2),\mathcal L(u\,w^2)\big)$ is identical at infinitely many zero-translation primes, for every fixed $u$. A fixed $t$ that is nonsquare whenever the selected prime has zero translation does not exist: such a $t$ requires knowledge of the hidden primes. This is why the translating unit must be a fresh random $z$. (E4) is not a counterexample: it tests a quadratic character, and there "splits completely in $\mathbb Q(\sqrt D,\sqrt n)$" coincides with "zero translation" on the named primes.

## 3. What the one-sided structure does not do by itself

**Wall 1 (noninteractive exact pair).** By (E2) the probability that all of $M$ independent $z$'s fail is exactly $2^{-\kappa M}>0$. Under the seed-in-output construction the final pair is identical on those seeds. Removing this by conditioning needs a public sampler supported on $\{z:z\sigma(z)\notin W\}$. That set contains $A^{\times2}$, every scalar and every product of the two, and its complement is defined by signs at a hidden prime. Claim D rules out the deterministic case. I have no theorem for general public samplers.

**Lemma (the two-message coset test does not compose).** The leaf test is: $V$ sends $s=w^2t^c$, $P$ answers $c'$. If $t\in W$ every strategy has acceptance probability exactly $2^{-k}$ over $k$ challenges; if $t\notin W$ the answer is determined by $s$; on disjoint instances the simulator $(c,w)\mapsto(c,w,w^2t^c,c)$ is exact without a witness. Now fix public units $t_j=z_j\sigma(z_j)$, $j\in J$, let $V$ send independent $s_j=w_j^2t_j^{c_j}$, and let $P$ answer $c'_j=c_j$ when $t_j\notin W$ and with a fair guess otherwise. In the honest view $\Pr[c'_j\neq c_j\mid z_j]=\tfrac12\,[z_j\sigma(z_j)\in W]$. A simulator whose joint output on $(z_j,c_j,s_j,c'_j)$ is within TV $\varepsilon$ of the view decides $z\sigma(z)\in W$ with error at most $4\varepsilon$ over uniform $z$.

*Proof.* For one $j$ the TV bound gives $\mathbb E\big|\tfrac12[z\sigma(z)\in W]-g(z)\big|\le\varepsilon$, where $g(z)$ is the simulated mismatch probability given $z_j=z$. On $Z$ with $g<1/4$ and off $Z$ with $g\ge1/4$ the integrand exceeds $1/4$, so the error mass of the threshold decider is at most $4\varepsilon$. $\square$

So a transcript that challenges every leaf and asks the prover to name the hidden bit carries the hidden set $\{j:t_j\notin W\}$, and simulating it is the average-case distinguishing problem for the tag pairs. Main's protocol does not use this test: its verifier never recognizes a disjoint tag.

**Wall 3 (GM-style selection).** On a no input every key $w^2\prod_i z_i\sigma(z_i)$ lies in $W$, so a commitment $w'^2\,\mathrm{key}^b$ is perfectly hiding and openable both ways by anyone holding roots. A key certified nonsquare by a public functional, such as $\mathrm{Jacobi}(\mathrm N_{E/R}(\mathrm{key}))=-1$, makes $b$ public, since the functional is multiplicative and $\mathrm N(w'^2)$ is a square. A hidden nonsquare key binds but does not hide, and the prover's bit choice is then truth-dependent. Direct.

**Reconciliation with [[semiprime-factor-predicates-perfect-zk]].** As I read that claim, its tags are exactly (E1) with the verifier-frozen $z$, its gate is (E4), and its soundness on a no input comes from binding: at a true endpoint the opening sets are disjoint, so only one challenge can be answered. The $2^{-\kappa}$ slack appears there as a false-negative probability that is budgeted at $1/100$ on a no input, and it does not touch the hiding law on a yes input. Perfect zero knowledge constrains the simulator on yes inputs only, so Wall 1 is not an obstruction to that protocol; it constrains only a noninteractive exact pair. Walls 2 and 3 rule out the two naive compositions above and nothing in that claim. I have not checked the construction logs behind it.

## 4. Why GRH anchors are not replaced by random torsors or the additive channel

**Random torsors give no right-hand side.** By [[uniform-random-cyclic-frobenius-torsors]] the translations are independent uniform in $C_d^2$ and types add publicly. The leaves available on such torsors are $[a_p=0]$ under a naming selector, scalar multiples (which test $d/\gcd(k,d)\mid a_p$) and sums. Together they determine the annihilator subspaces $\{\lambda:\sum_i\lambda_i a^{(i)}_p\equiv0\pmod h\}$ at $p$ and at $q$ separately: the projective classes of the translation vectors over $\mathbb F_h$, with unrelated unit scalings. Only cyclotomic rows have a public functional of the translations, namely $\psi\mapsto\psi(N)$. Without it there is nothing to solve for. This is a statement about what the construction supplies, not an impossibility theorem.

**The additive channel has equality, not disjointness.** [[quadratic-additive-residue-labels]] gives identical laws for equal residues. Distinct residues are separated only in TV, because tags over random $(a,b)$ occupy both square cosets. Exact disjointness would need the $(a,b)$-support inside a set where the sign is constant, which is again a hidden set. The deterministic core of the channel is (E4).

**Correction.** I had assumed that unconditional effective Chebotarev could only give rows of size exponential in the bit length and so could not replace GRH. Main's claim removes that objection by restricting to odd $d$ (CRT primes $3\bmod4$), using [Thorner–Zaman, Theorem 1.1](../papers/thorner-zaman-chebotarev.md) at $X=2^{\mathrm{poly}}$, and building the row in time polynomial in $d,\log t$. The workspace note on that theorem warns that it does not discard an exceptional zero in every class; the claim answers this with the Heilbronn–Stark argument for odd-degree normal fields. I did not check that argument.

## 5. Alternative semiprime decode: two rows instead of a zero row

**Established (the algebra), not run.** Let $N=pq$ be squarefree and odd, $d=h^f$, rows $t\equiv1\pmod d$ coprime to $N$, $x_t=L_{t,d}(p)$, $y_t=L_{t,d}(q)$, public $S_t=x_t+y_t=L_{t,d}(N)$. Let $A,C$ be units of Jacobi symbol $-1$. For a singleton namer the bits are exact zero tests: $Z_A(\psi)=[\psi(p)=0]$, $Z_C(\psi)=[\psi(q)=0]$.

For an ordered pair of rows $(t,\ell)$ the decoder:

1. requires $Z_A(L_{t,h})=Z_C(L_{t,h})=0$, so $x_t,y_t$ are units;
2. finds the unique $j_\ell$ with $Z_A(L_{\ell,d}-jL_{t,d})=1$ and the unique $k_\ell$ with $Z_C(L_{\ell,d}-jL_{t,d})=1$;
3. solves $y_t=(S_\ell-j_\ell S_t)(k_\ell-j_\ell)^{-1}$ and $x_t=S_t-y_t$, which needs $k_\ell-j_\ell$ to be a unit;
4. for every other row $\rho$ with unique $(j_\rho,k_\rho)$ checks the public identity $S_\rho=j_\rho x_t+k_\rho y_t$;
5. sets $x_\rho=j_\rho x_t$ for the target primes and reconstructs $x$ by CRT; accepts iff $x\mid N$ and $1<x<N$.

*Proof.* On true bits the set $\{j:x_\ell=jx_t\}$ is a singleton iff $x_t$ is a unit, and it is $\{j_\ell\}$; likewise for $y$. Then $S_\ell=j_\ell x_t+k_\ell y_t$ and $\det\begin{pmatrix}1&1\\j_\ell&k_\ell\end{pmatrix}=k_\ell-j_\ell$. Step 4 holds because $S_\rho=j_\rho x_t+k_\rho y_t$ for every row. $\square$

*No false positives.* If $x_t\equiv0\pmod h$ the comparison set is empty or is a coset of the kernel of multiplication by $x_t$, which has at least $h$ elements; so step 2 never passes. With one-sided false negatives, bits equal to 1 are always true, so the passing sets only shrink. An accepted $x$ divides $N$. If $A$ and $C$ name the same prime then $k_\ell=j_\ell$ and the pair is skipped: opposite names need not be forced or certified.

*Completeness.* It suffices that two rows satisfy: $x_t,y_t$ units and $x_ty_\ell-x_\ell y_t$ a unit, i.e. that $(x_t,y_t),(x_\ell,y_\ell)$ form a basis of $(\mathbb Z/d)^2$. For independent uniform pairs this has density $\prod_{h'\mid d}(1-1/h')(1-1/h'^2)$, which is $3/8$ at $d=2,4$ and $16/27$ at $d=3,9$.

*Status.* Since zero rows exist unconditionally by Main's claim, the only remaining content is: no zero-translation requirement, a public consistency check in step 4, and automatic drop-out of same-name selector pairs. For $m$ primes the same reduction gives one public equation $S_t=\sum_i c_i u^{(i)}_t$ per row in the $m$ unknown scales $c_i$: an $m\times m$ system over $\mathbb Z/d$. Its invertibility for every input is again a statement about a field with $m$ radicals, so this does not extend the unconditional result beyond semiprimes.

## 6. Arbitrary support

* Soundness on every seed holds by (E2)(a) for any tuple.
* A firing pair on a multi tuple may combine two different selected primes and so mark a wrong residue for a prime it does not name. The tag itself stays a true statement. Placing the public CRT, divisibility and threshold test inside the formula removes such marks, as in [[quadratic-additive-factor-threshold-szk]]. The formula stays monotone in the marks: it is an OR over choices of one marked residue per CRT prime of a public test, so it is false on every partial record whenever it is false on the full true record. This is a derivation from the claim text of Main's composition rule, not a check of its construction log.
* Absolute logs for $m\ge3$ are not obtained; see the end of Section 5.

## 7. Not obtained

* No theorem that every public sampler hits the all-square event with positive probability.
* No extension of the perfect-zero-knowledge result to three or more prime factors.
* No machine check of the two-row decode, of Claim D, or of the (E2) identity on a multi tuple.
* Prime powers and multiplicities are not covered by Section 5.
* I did not read [[compact-prime-conductor-torsor]] or the two construction logs cited by Main's claim.

## 8. First checks, not run

1. Two-row decode on a factored reference such as $N=101\cdot103$ at $d=4$ with rows $t\in\{13,17,29,37\}$: every accepted $x$ divides $N$ under scrambled bits, and same-name selectors are always skipped.
2. Claim D on $K_0=\mathbb Q(\zeta_5)$, $d=4$: for a fixed unit, the split primes below $10^4$ at which it is a square are all $1\bmod5$.
3. $\Pr[z\sigma(z)\notin W]=1-2^{-\kappa}$ on a two-prime selector tuple with two zero-translation primes, by exhaustive enumeration in a rank-3 algebra over $\mathbb F_5\times\mathbb F_7$.
