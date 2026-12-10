# Ternary seed escape: what closed, what is open

**Main-agent corrections at close.** This scratch argument did not yield either requested algorithm. The line membership/witness test in §3 and the reciprocity identity in Lemma 1 are useful. Do **not** use the following further implications in the original text:

- A single supplied square root of $-1\bmod n$ for $n$ supported on primes $1\bmod4$ gives a Gaussian divisor of norm $n$, not in general a proper rational divisor of $n$. For $n=65$, $8+i$ already has norm $65$. The asserted equivalence in §2 and its summary table has not been established. Independent CRT-incompatible roots would be different.
- $\chi(A)=+1$ does not force each prime of a sum of two squares $A$ to split in $\mathbb Q(\sqrt{-n})$. Take $n=5$, $A=221=13\cdot17=10^2+11^2\equiv-2^2\bmod5$. Both $13$ and $17$ have $\chi_{-20}=-1$. Also a near-one real zero *enriches* negative-character prime classes; it depletes positive classes. If an auxiliary requires each prime to split, that requirement comes from the extra root modulo the auxiliary, not the aggregate sign. Lemma 1 alone does not give the no-composite-strategy verdict.
- On $c,pe_i$, the bilinear Gram for the local form $|\cdot|^2/p$ is $\left(\begin{smallmatrix}|c|^2/p&c_i\\c_i&p\end{smallmatrix}\right)$. Its determinant is $-c_i^2\bmod p$, as required. In the chart normalize $c_3=1$ before using the three indicated integral basis vectors; otherwise compute an HNF basis. The norm-one test also follows immediately from fixed-dimensional shortest-vector search, since the form has positive integral values.
- The upper bound (2) counts the good lines in the uniform chart. It gives neither a lower bound nor a success bound for an arbitrary Hopf line source. No expected-trial estimate, asymptotic equality for the class number, optimality of a producing algorithm, or impossibility of a general descent is claimed from this scratch argument. The numerical chart checks, including both kinds of line at $n=21$, are now [independently reproducible](../checks/ternary_seed_lines.py).

Status of the two targets at the stopping point. No unconditional polylog-bit routine for a primitive ordinary three-square point on every admissible unfactored $n$ was constructed, and no better split of the Blum fixed ternary was found. Two things are established below: a parity lemma saying that *no* factorization trick removes the sphere-field exceptional zero from the progression route, and a proved *receptor*: every primitive isotropic line modulo $n$ yields, by lattice reduction alone and with no split prime and no modular root, either a sphere point or a certificate that this line carries none. The producer side of that receptor is open. Labels: **[P]** proved in this note by hand, **[N]** numerically observed only, **[O]** open.

Throughout $n$ is odd, $n\not\equiv7\pmod8$, and where stated squarefree. Powers of four are removed first.

## 1. The wall

A primitive sphere point is the same thing as a positive-definite integral ternary lattice $T$ of determinant $1$ with a primitive vector $e_3$, $e_3^2=n$: rank-three reduction identifies $T$ with $\mathbb Z^3$. Pollack–Schorn write $T=\left(\begin{smallmatrix}a_{11}&b&1\\b&a_0&0\\1&0&n\end{smallmatrix}\right)$, which is integral exactly when

$$a_0\equiv-r^2\pmod n\ \text{with }r\ \text{known},\qquad b^2\equiv-n\pmod{a_0}\ \text{computable}.\tag{1}$$

The second condition forces every prime factor of $a_0$ coprime to $n$ to split in $K=\mathbb Q(\sqrt{-n})$. The first is a *root modulo the unfactored number*. Every route I could construct supplies that root from one of three sources:

- **(R1)** a progression of modulus $\asymp n$: $a_0=kn-r^2$ prime or semiprime. Chebotarev applies; the class has $\chi_K=+1$, so it is depleted by $\Delta=\min(1,(1-\beta)\log X)$ exactly when $\chi_K$ itself is the exceptional character.
- **(R2)** prime values of a quadratic polynomial: $n-w^2$, or $ny^2-x^2$. Unproved in all forms.
- **(R3)** a square root modulo composite $n$. Equivalent to factoring for Blum-type $n$.

**Lemma 1 [P] (parity).** Let $A$ be odd, $(A,n)=1$, $A\equiv-(\text{square})\pmod n$. Then with $\chi_K$ the sphere character ($\chi_{-n}$ if $n\equiv3\bmod4$, $\chi_{-4n}$ if $n\equiv1\bmod4$): $\chi_K(A)=-1$ when $n\equiv3\bmod4$, and $\chi_K(A)=\left(\frac{-1}{A}\right)$ when $n\equiv1\bmod4$.

*Proof.* If $n\equiv3\bmod4$, $\left(\frac{-n}{A}\right)=\left(\frac{-1}{A}\right)\left(\frac{A}{n}\right)(-1)^{\frac{n-1}{2}\frac{A-1}{2}}=\left(\frac{A}{n}\right)=\left(\frac{-1}{n}\right)=-1$. If $n\equiv1\bmod4$, imprimitically $\chi_K(A)=\left(\frac{-1}{A}\right)\left(\frac{A}{n}\right)=\left(\frac{-1}{A}\right)$. $\square$

Consequences. For $n\equiv3\bmod4$ the root-carrying class is $\chi_K$-odd: any factorization $A=\prod P_i$ has an odd number of inert factors, so under a $\chi_K$ zero at least one factor is depleted, whatever the number of factors and whatever their residues mod $4$. For $n\equiv1\bmod4$ a two-square number $A=a^2+b^2$ has all odd-exponent primes $\equiv1\bmod4$, so $\chi_K(A)=+1$ and all of them are split, hence all depleted. This is why the one-or-two-prime branch of the existing construction is not improved by allowing more or other composite auxiliaries: the obstruction is the class, not the number of primes.

## 2. What the class-number compensation buys: the genus, not the root

**[P] per-class compensation** (already in [exceptional-field-escape](2026-12-08-exceptional-field-escape.md)): for a supplied positive-definite class $S$ of discriminant $D$, split primes of norm $\le X$ per class number about $(\operatorname{Li}(X)-\operatorname{Li}(x^\beta))/h\asymp \delta X/h$, and $h\asymp\delta\sqrt{|D|}\log^2|D|$, so the per-pair prime probability is inverse polylogarithmic even when $\chi_{D_0}$ carries the zero. This is the only mechanism found that is blind to the sphere-field zero.

**Principal-genus distinction [P].** For odd squarefree $n\equiv1\bmod4$ the genus of the perpendicular plane of a sphere point has characters $\big(\left(\frac{-1}{p}\right)\big)_{p\mid n}$. It is the principal genus exactly when every $p\mid n$ is $\equiv1\bmod4$. A principal-form prime $P=x^2+ny^2$ satisfies $P\equiv x^2\pmod n$, sits in the principal genus, costs $O(\log^2|D|)$ sampled pairs by the compensation above, and supplies $\sqrt{-n}\bmod P=xy^{-1}$ with no factorization of $P$. So:

- If some $p\mid n$ is $\equiv3\bmod4$ (Blum radii in particular), principal norms are in the **wrong genus** and are unusable.
- If all $p\mid n$ are $\equiv1\bmod4$, the genus is right and the $\bmod\,P$ root is free, but the $\bmod\,n$ root of $-P\equiv-x^2$ is $\pm x\sqrt{-1}$, and a source of $\sqrt{-1}\bmod n$ without the factorization is a factorization ($\gcd$ with $x-i$ in $\mathbb Z[i]$). That is (R3).

The compensation supplies the genus and the root modulo the auxiliary; the root modulo $n$ is the entire difficulty. [N] Example $n=65$: $P=101=6^2+65$, $48^2\equiv-101\pmod{65}$ with $48=6\cdot8$, $8^2\equiv-1$.

**Real-norm candidate $\ell=ny^2-x^2$ [P].** It has the right genus and the known root $x$; it is the (R1) family with $k=y^2$. Using it needs $\ell$ factored with $\sqrt{-1}$ available at its factors ($-n\equiv-(x/y)^2\bmod\ell$), for instance $\ell$ prime $\equiv1\bmod4$. Its splitting is then forced: $\left(\frac{-n}{\ell}\right)=\left(\frac{\ell}{n}\right)=\left(\frac{-1}{n}\right)$, so for $n\equiv1\bmod4$ it is automatically split and for $n\equiv3\bmod4$ automatically inert. By Lemma 1 its class is $\chi_K$-fixed, so the sign question raised in discussion is not adjustable. The per-class compensation does **not** transfer: $ny^2-X^2$ is the norm form of the real field $\mathbb Q(\sqrt n)$, where the count per ideal class carries $h^+\mathrm{Reg}$, the regulator is not polylog-computable, and no Chebotarev statement yields prime values of this quadratic family at provable polylog density. With $y$ fixed it is $n-x^2$. So the compensation (which needs a supplied class with a known $\bmod\,n$ root) and the real-norm candidate (which supplies the root but no prime) do not combine; their combination is (R2). **[O]**

## 3. Isotropic-line receptor

**Theorem [P].** Let $n$ be odd squarefree and $c\in\mathbb Z^3$ primitive modulo $n$ with $n\mid|c|^2$. Put $\Lambda(c)=\mathbb Zc+n\mathbb Z^3\subset\mathbb Z^3$ with the form $q=|\cdot|^2/n$. Then:

1. $q$ is integral and positive definite on $\Lambda(c)$, of rank $3$ and determinant $n$.
2. For every $p\mid n$ (also $p\mid n$ only to the first power): $\Lambda(c)_p\cong H\perp\langle-p\,n/p\rangle$, a hyperbolic plane plus a line of scale $p$, independently of $c$; and $\Lambda(c)_q=\mathbb Z_q^3$ for $q\nmid 2n$. So all $\Lambda(c)$ lie in one genus $\mathcal G_n$, the genus of $\langle1\rangle\perp P_v$ for a sphere point $v$. $\mathcal G_n$ equals the genus of $\langle1,1,n\rangle$ iff every $p\mid n$ is $\equiv1\bmod4$.
3. The vectors of $q$-norm $1$ in $\Lambda(c)$ are exactly the sphere points $v$ with $v\equiv\lambda c\pmod n$.
4. Whether such a vector exists is decided, and the vector found, in polynomial bit time: LLL-reduce the basis $(c,ne_1,ne_2)$ (a basis when $c_3$ is a unit; otherwise a Hermite basis) and enumerate the vectors of $q$-norm at most $4$.

*Proof.* (1) For $x=\alpha c+nw$, $y=\alpha'c+nw'$ the dot product is $\alpha\alpha'|c|^2+n(\alpha c\cdot w'+\alpha'w\cdot c)+n^2w\cdot w'$. The index is $n^2$, so the determinant is $n^4/n^3$. (2) Locally $\Lambda_p=\mathbb Z_pc+p\mathbb Z_p^3$. Choose $i$ with $c_i$ a unit and write $|c|^2=pk'$. In the form $|\cdot|^2/p$ the plane $\langle c,pe_i\rangle$ has doubled Gram $\left(\begin{smallmatrix}2k'&c_i\\c_i&2p\end{smallmatrix}\right)$, of unit determinant $4k'p-c_i^2$; it is isotropic because minus its determinant is $\equiv(c_i/2)^2$, hence $\cong H$. Its orthogonal line has determinant $p$ times a unit $\equiv-1$ modulo squares; converting back to $q$ multiplies by $n/p$. (3) Such a $v$ has $|v|^2=n$ and lies in $\Lambda(c)$; conversely a $q$-norm-one vector of $\Lambda(c)$ is such a $v$. (4) LLL returns $b_1$ with $\|b_1\|^2\le4\lambda_1^2$; if $\lambda_1=1$ the vectors of norm at most $4$ include a norm-one vector and are finitely many in rank three. $\square$

So the construction proposed in discussion is a correct **receptor**: a good isotropic line gives a point unconditionally, with no split prime, no congruence root and no progression. The genus statement is the part that holds for *every* line; the class does not.

**Producer side [P, bound] [O, beyond it].** Good lines are the lines of sphere points. Each good lattice contains at least $\pm v$, so

$$\#\{\text{good lines with }c_3=1\}\ \le\ r_3(n)/2,\qquad \#\{\text{all such lines}\}=\prod_{p\mid n}\Big(p-\big(\tfrac{-1}{p}\big)\Big). \tag{2}$$

This is $O\!\big(h(D)/\prod(p\mp1)\big)$, about $n^{-1/2}$ for a semiprime. Nothing is proved about lines produced without a sphere point. Free lines exist: for a uniform $Q\in S_n$ from the unfactored four-square sampler, $c=Qi\bar Q$ has $|c|^2=n^2$ and is primitive with constant probability.

**[N] Finite controls** (transient standard-library scripts in `/tmp/iso_final.py`, `/tmp/hopf_dir.py`; not copied to `checks/` because this assignment allows writes to this file only). Core of the receptor test: LLL on rows $(c,ne_1,ne_2)$, enumerate coefficient vectors with $|v|^2\le\|b_1\|^2$, keep $v$ with $n\mid|v|^2$, report $\min|v|^2/n$.

| $n$ | all lines | good | bad (minimum) |
|---|---:|---:|---|
| 13 | 12 | 4 | 2 (8) |
| 21 | 32 | 24 | 2 (8) |
| 33 | 48 | 24 | 2 (24) |
| 35 | 32 | 16 | 2 (16) |
| 65 | 48 | 24 | 3 (24) |
| 77 | 96 | 48 | 2 (48) |
| 105 | 128 | 32 | 3 (64), 2 (32) |
| 15 ($\equiv7\bmod8$) | 16 | 0 | 2 (16) |

In every row the doubled Gram matrix of $q$ modulo each $p\mid n$ had rank $2$ and a nontrivial zero, as in Theorem 2. At $n=21$ the line $c=(17,2,1)$ (from $293=17^2+2^2\equiv-1$) is good and returns $(-4,2,1)$; the line $c=(4,5,1)$ (from $41\equiv-1$) is bad. The Pollack–Schorn lattice for $n=21$ from $2\cdot31=3\cdot21-1$ is $\left(\begin{smallmatrix}2&11&1\\11&62&0\\1&0&21\end{smallmatrix}\right)$, determinant $1$; it does not use the line of its auxiliary prime. So the progression construction and the receptor are different consumers of the same prime, and the prime's line is good only by chance.

Hopf lines, counted over Lipschitz $Q$ with $d\ge0$ (primitive, $v_3$ a unit): good fraction $120/152$ at $21$, $120/216$ at $33$, $40/88$ at $35$, $64/128$ at $65$, $240/432$ at $77$, against all-line good fractions $3/4,1/2,1/2,1/2,1/2$. No enrichment beyond the uniform share of good lines was seen. No inference is drawn from these small inputs about the decay; (2) is the only bound and it is one-sided. The decay of the good fraction at larger $n$ was not measured (the optional run was cancelled).

**What the receptor gives unconditionally [P, from (2) with the class-number formula]**: repeated Hopf lines produce a point in about $\prod(p\mp1)/h(D)$ polynomial-bit trials. That is subexponential in general and, in the exceptional field ($h\asymp\delta\sqrt{|D|}\log^2$), about $\sqrt{|D|}/(\delta\log^2)$ trials: worse than the depleted progression search by that factor. It does not resolve the exceptional field.

Not covered: $p^2\mid n$, even $n$, and lines with $\gcd(c_3,n)>1$.

## 4. Descent does not remove a non-square multiplier [P]

With $c,\beta$ pure and $\beta\equiv\lambda c\pmod k$, the product $c\beta=-(\mathbf c\cdot\mathbf\beta)+\mathbf c\times\mathbf\beta$ is divisible by $k$, but $c\beta/k$ is pure only if $\mathbf c\cdot\mathbf\beta=0$ exactly, not merely modulo $k$. Otherwise it is a four-square representation of $k'n$. Imposing both conditions puts $\beta$ in a rank-two lattice of determinant $\asymp kn\cdot k$, whose shortest vectors have $|\beta|^2\asymp k^2n$: $k'\asymp kn$, no descent. The case $k=3$ gives the scalar quaternion. So "usual integral neighbour gives norm $n^2$" cannot be repaired by descent; the ordinary integral neighbour of an isotropic line is a point at $n^2$, and points at $n^2$ are already plentiful.

## 5. Blum fixed ternary

**[N]** Direct enumeration agrees with [fixed-ternary-blum-equivalence](../claims/fixed-ternary-blum-equivalence.md): $G=21^2$ has $48$ points, $32$ of content $3$ and $16$ of content $7$; $G=33^2$ has $64$, of contents $3$ ($48$) and $11$ ($16$). **[P]** Such a point is $p\,Qi\bar Q$ with $N(Q)=q$ (or with $p,q$ exchanged), so producing one is producing a quaternion of norm $q$. Hecke operators and genus moves send content-one points (norm-$N$ quaternions) to content-one points, so no move between forms of the genus reaches these points. The sphere at $N$ itself has content one and exposes no gcd ($21$: permutations of $(\pm1,\pm2,\pm4)$). For Blum $n$ the principal-genus primes of §2 are in the wrong genus, so §2 does not even reach the root question there. No better direct split.

## 6. Where each route stops

| Route | Established | First unproved step |
|---|---|---|
| Progression, one or two primes | depleted iff $\chi_K$ exceptional; Lemma 1 forbids repair by more factors | a prime in a $\chi_K=+1$ class at inverse-polylog density |
| Supplied-form prime values | polylog per pair, blind to the zero | a supplied class in the sphere genus whose leading coefficient has a known $\bmod\,n$ root |
| Principal norms | right genus iff all $p\equiv1\bmod4$ | $\sqrt{-1}\bmod n$ (factoring) |
| Real norm $ny^2-x^2$ | right genus, known root, forced split sign | prime values of a quadratic (R2); no compensation without a regulator |
| Isotropic-line receptor | Theorem §3; certificate in poly time | a producer of good lines of density beyond (2) |
| Descent from $kn$ | impossible (§4) | — |
| Blum $G=N^2$ | all points expose a factor | a norm-$q$ quaternion |

No route reaches the exceptional field. The one live question is the producer for the receptor; its cheapest probe is whether any unfactored source of lines (Hopf images at $km$, products of Hurwitz quaternions) gives a good fraction measurably above $h(D)/\prod(p\mp1)$ at semiprimes near $10^6$–$10^8$. The bound (2) is one-sided and says nothing about enrichment, so the probe can only exhibit a mechanism, not prove one absent.
