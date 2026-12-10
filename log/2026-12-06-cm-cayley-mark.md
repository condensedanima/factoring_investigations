# A rational prime mark for a two-evaluation CM sieve

The mark can be planted. For a small prime $\ell$, mark $T=\ell^e$ with $e$ of polynomial size. I construct two CM fields with the same conjugate evaluations modulo $N$. In the first field $(1-\theta)/(1+\theta)$ evaluates to $T$ and its entire divisor is $k(\mathfrak p_+-\mathfrak p_-)$ for one chosen small prime $\pi$. The second polynomial has no root over $\pi$ in the sieve variable. All coefficients, including those prescribing this marked divisor, have $O(n^{2/3+8\delta})$ bits on the schedule below. The construction needs no factorization of $N$ or computation of units or ideal classes.

A signed valuation span then suffices for an order certificate. On $N=13843$ I obtained a $29\times29$ integer matrix with determinant of absolute value 204120. Its certificate gives $3^{1632960}=1\pmod N$ and a gcd of 109. Dropping the final denominator layer from the sieve leaves the marked direction outside the span. I do not have a general smooth-column supply theorem for these fields. In particular this does not yet improve the unconditional deterministic polynomial-space factoring bound.

## Why the mark needs a change

Let $f$ be a primitive polynomial of degree $d$ with positive leading coefficient $c$ and distinct positive real roots $\eta_j$. Suppose it is irreducible. With $F=\mathbb Q(\eta)$ and $K=F(\theta)$, $\theta^2=-\eta$, we have $[K:\mathbb Q]=2d$: a square in the totally real field $F$ cannot equal $-\eta$. Write $\bar\theta=-\theta$. For rational integers $a,b$ use

$$R(a,b)=\frac{a-b\theta}{a+b\theta},\qquad H(a,b)=c\prod_{j=1}^d(a^2+\eta_j b^2)=(-1)^d b^{2d}f(-a^2/b^2).$$

The second expression is read homogeneously. Assume $f(-m^2)=0\pmod N$, $(c,N)=1$. The maps $\theta\mapsto \pm m$ are defined over $\mathbb Z[1/c]$ and extend to the denominators whose images are units. Write $g(a,b)=(a-bm)/(a+bm)$ under these guards. The two images of $R$ are $g$ and $g^{-1}$.

Projecting the usual rational mark into the minus part loses it: $(1-\text{conjugation})\operatorname{div}(\ell)=0$. Equivalently, if $\ell^E\prod R(a,b)^{x_{a,b}}$ is a unit, its product with its conjugate is the rational unit $\ell^{2E}$, so $E=0$. Doing this in two fields with a common evaluation does not fix either individual unit equation.

Nor does a torsion value from an unmarked cancellation by itself distinguish the local orders. If its order in the field is $j$, its image satisfies $\Phi_j$ at each $p\mid N$. For $p\nmid j$ every root of $\Phi_j$ in $\mathbb F_p$ has exact order $j$, by separability of $X^j-1$. In particular an unmarked unit product in a field with only the two rational roots of unity gives one global sign.

There is also a numerical obstruction. If $g(a,b)=t\pmod N$ for an integer $t>1$, then $(1-t)a=(1+t)bm\pmod N$ and

$$0<N\ \le H((1-t)a,(1+t)b)\ \le (1+t)^{2d}H(a,b). \tag{1}$$

Indeed the middle integer vanishes modulo $N$ by homogeneity. Positivity at every real embedding gives both its nonvanishing and the upper bound. Thus for $d\log(1+\ell)=o(\log N)$ the direct linear mark $g(a,b)=\ell$ requires a norm value at least $N^{1-o(1)}$, regardless of rational rescaling of the evaluation. A large smooth norm is possible; the bound rules out the ordinary small-*value* justification. For any norm-one element $z$ of a CM field that can be evaluated at $t$, its primitive minimal polynomial $P$ of degree $s$ and positive leading coefficient $c_z$ gives $N\le |P(t)|\le c_z(1+t)^s$. All conjugates of $z$ have modulus one. This covers nonlinear attempts with a small finite denominator as well.

For a ratio of marks from *different* fields the comparable bound uses a resultant. Let their primitive minimal polynomials be $P_i$, degrees $s_i$, positive leading coefficients $c_i$. If their images satisfy $z_1=t z_2\bmod N$, then $P_2(Y),P_1(tY)$ have a common modular root and $N$ divides their resultant. Over $\mathbb C$ no roots coincide for $t>1$. The product over pairs of roots gives $N\le c_1^{s_2}c_2^{s_1}(1+t)^{s_1s_2}$. The product of the degrees is real slack; (1) alone does not exclude a two-field ratio of small height.

## Public polynomial construction

Take the [Brox schedule, §§2–3](../papers/brox-deterministic.pdf#page=4), using only its parameter sizes here. Put $n=\operatorname{bitlen}N$, $a_0=1/3$, $b_0=1/3+3\delta$, $c_0=1/3+6\delta$, $h=2/3+8\delta$, for fixed rational $0<\delta\le1/100$. Use $d=\lceil n^{a_0}\rceil$, $B=2^{\lfloor n^{b_0}\rfloor}$, $A=2^{\lfloor n^{c_0}\rfloor}$. We may assume $N$ is odd and has survived trial division through the saturation cutoff, in particular through $B$. Choose a target prime $B/2<\ell\le B$ and two further distinct primes $\pi_1,\pi_2$ in this interval. All choices can be enumerated. Take $e\ge1$ least with $T^{2d}\ge N$, $T=\ell^e$. Compute $\gcd(T-1,N)$ and $\gcd(T+1,N)$. A proper gcd splits; a gcd of $N$ gives $\ell^{2e}=1\pmod N$. Otherwise put

$$g=\gcd(T-1,T+1),\quad u=(T-1)/g,\quad v=(T+1)/g,\quad m=-u/v\pmod N,\quad P=-u^2,\quad D=v^2.$$ 

Here $u,v$ are coprime, $D$ and $D+P=4T/g^2$ are units modulo $N$, and $g(1,1)=T\pmod N$ in the preceding notation. Also $e=O(1+n/(d\log\ell))$ and $\log T=O(n/d+\log\ell)$.

For field $i$ choose $S_i=\pi_i^{k_i}$ to be the least power at least $2^{\lceil n^h\rceil}$. Prescribe $s_i=f_i(-1)=(-1)^dS_i$ exactly. The following coefficient rounding lemma allows this value, a modular root, and coefficient congruences to be imposed together.

Write $f(X)=s+(X+1)h_1(X)$, $\deg h_1\le d-1$. Fix any coefficient class $h_1\equiv h_0\pmod Q$, $(Q,N)=1$, and any rational target coefficient vector $h_*$. Set $w_j=P^jD^{d-1-j}$ for $0\le j<d$. The congruence at $P/D$ is

$$D^d s+(P+D)\,w^t h_1=0\pmod N.$$

With $h_1=h_0+Qz$ this specifies one residue for $w^tz\bmod N$. Write $z_*=(h_*-h_0)/Q$, and take the nearest integer in that residue class to $w^t z_*$. Denote it by $k$. The first and last entries of $w$ are coprime, so ordinary extended gcd produces an integral $z'$ with $w^t z'=k$. The real plane $w^t z=k$ contains the projection $z_*+(k-w^tz_*)w/\|w\|_2^2$. Subtract $z'$ and express the difference in the basis $-P e_j+D e_{j+1}$, $0\le j<d-1$, of $w^\perp$. Round those coefficients to integers and add the resulting vector to $z'$. Each coordinate sees at most two rounding errors. This gives the explicit bound

$$\|h_1-h_*\|_\infty\le C:=\frac Q2\left(|P|+D+\frac{N}{\max(|P|,D)^{d-1}}\right). \tag{2}$$

All operations here are on exact rationals. In particular the modulus is never searched through $N$ possible multiples. Since $D\ge T^2/4$ and $T^{2d}\ge N$, the last term inside parentheses is $\le4^{d-1}N^{1/d}$. The dot products, projections, and basis substitutions have polynomial bit length for the parameters used here (the powers of $P,D$ have $O(d\log(T+1))$ bits).

Here are coefficient classes for (2). In field $i$ impose the following congruences on $f_i$; each has the required value $s_i$ at $-1$ modulo its modulus, so division of $f_i-s_i$ by $X+1$ specifies $h_0$.

* Modulo 4 take $c_4X^d+2$ with $c_4=(-1)^d(s_i-2)\bmod4$, odd. This is Eisenstein at 2.
* At $\pi_i$ take $(X+1)(X-\nu)^{d-1}$, where $-\nu$ is a nonsquare. Then $-1$ is simple and the only roots in the sample variable $a$ of $f_i(-a^2)$ are $\pm1$.
* At the *other* marked prime $\pi_j$ take a nonzero multiple of $(X-\nu')^d$, again with $-\nu'$ a nonsquare. Scale it to the prescribed value at $-1$. Now $f_i(-a^2)$ has no root there.
* If preconditioning is wanted, take the constant $s_i$ modulo every odd prime up to $d$; the marked primes exceed $d$ for large inputs.

Use the product $Q$ of the indicated coprime moduli. Searching for a suitable nonsquare by scanning the residues costs at most $B\operatorname{poly}(n)$ time per such modulus. After those residues are available the coefficient construction is polynomial-bit time. We have $\log C=O(n^{2/3}+n^{b_0}+d\log(d+1))$.

To make the fields CM, put $r_j=(d+j)A^2$ for $1\le j\le d$ and take

$$f_*(X)=s_i\prod_j\frac{r_j-X}{r_j+1},\qquad h_*=(f_*-s_i)/(X+1).$$

At each endpoint $r_j\pm A^2/3$, $|f_*|\ge S_i/(9d)^d$ and the signs for the two endpoints differ. Write $H_x=(2d+1)A^2+1$. The rounding error there is at most $2d C H_x^d$. This is $o(S_i/(9d)^d)$ because $1-a_0<h$ and $a_0+c_0<h$. Hence $f_i$ has $d$ distinct positive real roots, and its leading coefficient is positive by its sign at $-1$. It is primitive: a content prime would divide $S_i$, but the leading coefficient is a unit at $\pi_i$. Eisenstein gives irreducibility. Check the leading coefficient against $N$ by gcd; on large inputs it is positive and $<N$, so a nonunit already gives a proper factor.

There is room for a public family of perturbations, preserving the mark and the same evaluations. For $d\ge4$ add

$$Q(X+1)(DX-P)(U_0+U_1 X),\quad |U_0|\le A^2 U_i,\quad |U_1|\le U_i,$$

where $K_0=2^{\lfloor n^{1/3+2\delta}\rfloor}$ and $U_i=\lfloor S_i/(K_0 Q(D+|P|+1)H_x^3)\rfloor$. At the isolating endpoints the change is at most $2S_i/K_0$, smaller than the sign margin. Neither the exact mark nor the coefficient classes change. Thus the whole family works for the *algebraic* assertions, and enumerating both parameter pairs costs $\exp(O(n^h))$ time with polynomial-size counters. The coefficients have $O(n^h)$ bits: the target polynomial has coefficients bounded by its absolute coefficient sum $S_i$, and (2) and the displayed perturbation bounds suffice for the rest. Finite smaller inputs can use guards and trial division.

## The divisor and the order certificate

In field one the numerator of $R_1(1,1)$ has adjusted norm supported on $\pi_1$ alone. More precisely apply the primitive nonmonic offset formula in [Brox (55), §12.1](../papers/brox-deterministic.pdf#page=25) to $(-1)^d f_i(-Y^2)$ and $(a,b)$, $\gcd(a,b)=1$. At each ideal the offsets in $a-b\theta$ and $a+b\theta$ agree, since $\theta$ and $-\theta$ have the same valuation. For the mark, $\pi_1$ does not divide the leading coefficient and $Y=\pm1$ are simple roots. The $+1$ branch is the unique prime over $\pi_1$ at which $1-\theta$ vanishes; it is unramified of residue degree one. Its adjusted valuation is $k_1$ since $|f_1(-1)|=\pi_1^{k_1}$. Conjugation gives the other branch in the denominator. Consequently

$$\operatorname{div} R_1(1,1)=k_1(\mathfrak p_+-\mathfrak p_-). \tag{3}$$

There is no offset row of ones and no unknown index in (3).

The two CM fields are nonisomorphic. Field one has a residue-degree-one prime over $\pi_1$. Field two cannot have one: its leading coefficient is a unit there, so reduction of $\theta_2$ at any degree-one prime would give a root of $f_2(-Y^2)$ in $\mathbb F_{\pi_1}$, which the coefficient prescription excludes.

A single second pure-power norm cannot cancel this mark in the short integer sieve. For $a>1$, $H_1(a,1)>H_1(1,1)=\pi_1^{k_1}$ by strict growth of every positive factor. If $H_1(a,1)=\pi_1^j$ then $j>k_1$. The only permitted roots at $\pi_1$ give $a\equiv\pm1\bmod\pi_1$. Dividing $f_1(-a^2)-f_1(-1)$ by $1-a^2$ gives $f_1'(-1)\ne0\bmod\pi_1$. Thus $v_{\pi_1}(a^2-1)=k_1$, and the odd prime power $\pi_1^{k_1}$ divides one of $a-1,a+1$. This is impossible for $2\le a\le A$ when $A+1<S_1$. Several signed columns can still cancel their other prime divisors.

For the small-value relation search, enumerate $A/2\le a\le A$ with $a\pm m$ units. A proper gcd already splits. Keep points at which both $|f_i(-a^2)|$ are squarefree and supported on odd primes in $(\sqrt B,B]$ not dividing the relevant leading coefficient. Require each hit in the polynomial in $Y$ to be a simple nonzero root. Orient each conjugate pair once, e.g. by the smaller of its two residues in $[0,p)$. A hit contributes $+1$ or $-1$ according to which root $a$ equals. This computes the signed divisor matrices $V_i$; all valuations not listed in a column are zero by the offset formula. Homogeneous samples and nonsquarefree values work as well when their full signed divisors can be certified, as in the check below.

Stack $V_1,V_2$ to give $V$. Let $b$ be (3) in the first block and zero in the second. If $b\in\operatorname{im}_{\mathbb Q}V$, let $C_V=VV^t$ and $r=\operatorname{rank}V$. Write $\Delta=e_r(C_V)>0$ for the last nonzero elementary symmetric coefficient of $C_V$. Its characteristic polynomial on its rational image has constant $(-1)^r\Delta$. Applying that polynomial to $b$ proves $\Delta b\in C_V\mathbb Z^{\#\mathrm{rows}}\subset V\mathbb Z^{\#\mathrm{columns}}$. Pick $x$ with $Vx=\Delta b$ for the proof. The two elements

$$R_1(1,1)^{-\Delta}\prod_a R_1(a,1)^{x_a},\qquad \prod_a R_2(a,1)^{x_a}$$

are global units of relative norm one. Every archimedean conjugate therefore has modulus one. Kronecker makes both roots of unity. A field of degree $2d$ contains roots of unity of orders at most $8d^2$, since $\varphi(j)^2/j\ge1/2$ by its prime-power factorization. Thus one may take $W=(8d^2)!$ without identifying either torsion group. The unit products lie in the specified localizations, so evaluate the equality of their $W$-th powers there. The identical $g(a,1)$ factors cancel and give

$$\ell^{eW\Delta}=1\pmod N. \tag{4}$$

In particular the multiplicity $k_1$ is *inside* $b$; it does not have to be inverted modulo an unknown group order. One may replace $\Delta$ by $r!\Delta$ to avoid a long exact division. Testing the augmented rank and regenerating the integer determinant coefficients bitwise takes $\exp(O(n^{2b_0}\log n+n^{c_0}))$ time and polynomial workspace per bounded search, by the [integer Gram/trace recurrence](2026-12-04-sealed-exponent-relations.md#computing-the-exponent-without-storing-the-matrix). An entry is a scan of the public evaluation points, trial divisions on polynomial-bit values, and comparisons of local root residues. Even listing all possible residue rows rather than just actual roots gives $O(B^2)$ rows. The entry widths are polynomial in $n$, and the exponent has $\operatorname{poly}(B,n)$ bits. The modular verification can stream them. Neither a real regulator nor a continued fraction occurs. In a full-row-rank square example $|\det V|$ alone clears $b$ by the adjugate.

There is also an unmarked consequence. On a common set of columns, if $\operatorname{rank}V=\operatorname{rank}V_1+\operatorname{rank}V_2$, the image is the product of the two marginal images. For *every* sampled $a$, take $b=(V_1[:,a],0)$. The same $W\Delta$ then annihilates every $g(a,1)$. These residues are not a specified positive-density set of small rational primes. The planted mark avoids having to prove saturation for them.

## The unproved supply step

A sufficient finite condition is that for at least $B/(6\log B)$ target primes the indicated box contains a pair with $b\in\operatorname{im}V$. On such inputs the verified exponents, [Brox Lemma 13.1](../papers/brox-deterministic.pdf#page=27), and the [polynomial-workspace supplied-order splitter](2026-12-06-lowspace-deterministic.md#supplied-order-splitting-in-polynomial-workspace) give a deterministic split in $\exp(O(n^h))$ time and polynomial space. Indeed $2b_0<h$, $1-b_0<h$, and the number of choices of the three primes is at most $B^3$. Multiplying rather than taking an lcm permits regeneration of the exponent factors. A count below the threshold is an observable failure. No density or general running time follows from the field construction alone.

The signed spans are not a specialization of Brox's Corollary 11.2. At points $a,a'$ the random linear coordinates of the new perturbation are $U_0-a^2U_1,U_0-a'^2U_1$. Their exact lattice step is $|a^2-a'^2|$, not $|a-a'|$ as in [Brox (35)](../papers/brox-deterministic.pdf#page=16). For an odd prime $p\mid a+a'$ with $p\nmid a-a'$, the *unperturbed and perturbed* norm values coincide modulo $p$. Outside the fixed congruences, if one value is uniform modulo $p$, the chance both avoid zero is $1-1/p$, not $(1-1/p)^2$. This matters also for primes between $d$ and $\sqrt B$ that must be absent from smooth values. The one-point progression now contains $(1-a^2)(u^2-v^2a^2)$; at a protected residue the divisibility of $a^2-1$ by $\pi_i^2$ can force failure of squarefreeness. The factors all split into linear integer forms, but the two-point local corrections, exceptional progressions, and survival of the marked signed direction must be justified for those forms. Joint smoothness counts or the two marginal ranks are insufficient. If both fields enforce the same signed root pair at a prime, even arbitrarily many squarefree columns have *identical* rows there and cannot isolate its mark. The excluded roots in the second field prevent that particular obstruction.

## Exact controls

I ran [`python3 checks/cm_cayley_mark.py`](../checks/cm_cayley_mark.py), CPython 3.14.8, standard library. For $N=13843$, $\ell=3$, $e=4$, $\pi=17$, the public formulas give $T=81$, $m=3713$,

$$c_1=17(1-m^2)^{-1}\bmod N=11,\quad h_1=17-c_1=6,\quad h_2=-m^2\bmod N=1259.$$

Use $\theta_1^2=-6/11$ and $\theta_2^2=-1259$. The field radicands are $-66,-1259$, so both torsion exponents are 2. The mark has valuation $-1$ on the chosen orientation at 17. Enumerate coprime $1\le a\le73$, $1\le b\le7$, omitting $(1,1)$. Keep the forms whose split-prime divisors in both fields are at most 97. For a quadratic radicand $\delta$ write each ratio as $(x-y\sqrt\delta)/(x+y\sqrt\delta)$ after removing $\gcd(x,y)$. At a ramified or inert prime the conjugation-fixed valuation cancels. At a split odd prime the sign is decided by one root of $\delta$ and the multiplicity is read from $x^2-\delta y^2$. Neither field splits at 2. The script checks the localization on every retained form; it finds no nonunit. If only integer sampling is desired, replace both $\theta_i$ and $m$ by 420 times their former values, take the mark at 420, and sample the integers $420a/b$. The ratios are unchanged. The computation checks this equality.

With $b\le6$ the signed matrix has 29 rows and 26 columns, rank 26 and augmented rank 27. Both marginal row ranks are full (14 and 15). With $b\le7$ there are 29 columns and rank 29. The determinant certificate takes $E=2\cdot4\cdot204120=1632960$; $\gcd(3^{25515}-1,13843)=109$. The exact rational solve on the same matrix needs multiplier only 189, giving $E=1512$ and $\gcd(3^{189}-1,13843)=109$. No factor of $N$ enters either construction.

The second control uses (2) twice with $N=1022117$, $d=4$, $A=3$ and marked primes 17 and 19. It obtains the same root $m=408846$, exact prime-power marks of bit lengths 70 and 68, and disjoint positive root brackets for both base polynomials. The control uses the explicit sign-error bound to set its toy heights rather than rounding the asymptotic schedule at this input. Neither computation tests the asymptotic span supply.
