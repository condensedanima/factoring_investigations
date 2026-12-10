# HeckeAnalyticAdvance — research return

**Unconditionally, for every \(\epsilon>0\) and every sufficiently large prime \(p\equiv7\pmod8\), there is a nonsquare supersingular Legendre parameter of multiplicative order \(>p^{1-\epsilon}\).** In fact there are \(\gg_\epsilon h(-p)\) such parameters. There is **no roughness assumption on \(p-1\)** in this theorem.

For \(p\equiv3\pmod8\), the same uniform near-primitivity result holds for Stănică’s admissibility interval, using the ordinary traces \(\pm4\). If one insists on **supersingularity**, the uniform bound I obtain in that class is \(>p^{3/4-\epsilon}\); it improves to \(>p^{1-\epsilon}\) outside a set of primes of relative density zero. For \(p\equiv1\pmod8\), a rational supersingular Legendre parameter is impossible: full rational 2-torsion would give \(4\mid p+1\). The relevant traces there are \(\pm2\).

There is also an unconditional result for **actual primitive roots**. If \(A_a(X)\) counts trace-admissible primes \(p\le X\), \(p\equiv a\pmod8\), then
\[
 \lim_{X\to\infty}\frac{(\log X)^2}{X}A_a(X)=+\infty
 \qquad(a=1,3,7).
\]
For \(a=3,7\), this remains true counting only primitive **supersingular** parameters. This answers the infinitude part of Problem 2.8, but is not a positive-density theorem or a proof of the every-prime assertion in Problems 2.13–2.14.

The construction is a horizontal Hecke tower. The ingredient that makes it work at the size of a supersingular packet is a multiplicative-subgroup incidence bound **strictly below \(\sqrt p\)**. A square-root-error equidistribution estimate on the ambient modular curve would not suffice.

### 1. A subgroup bound on a curve

Let \(C\) be a fixed smooth projective curve and \(f_1,\ldots,f_s\) fixed rational functions whose divisors are linearly independent. Work in good characteristic \(p\), with this independence preserved. For positive integers \(d_i\), put
\[
 H=\min_{\varnothing\ne J\subseteq\{1,\ldots,s\}}
       \left(\prod_{i\in J}d_i\right)^{1/(2|J|-1)}.
\]
With constants depending only on the curve and functions, if \(H^2<c p\), then
\[
 \#\{P\in C(\overline{\mathbf F}_p): f_i(P)^{d_i}=1\ \text{for all }i\}
 \ll H. \tag{1}
\]
In particular, if all \(d_i\le B\), we can use \(H\le B^{s/(2s-1)}\). The orders need not be equal or even comparable.

Here is a proof. Retain a subset attaining the minimum and denote its size again by \(s\). The case \(s=1\) is the degree bound, so assume \(s\ge2\). Every nonempty subproduct satisfies
\[
 \prod_{i\in J}d_i\ge H^{2|J|-1},\qquad \prod_i d_i=H^{2s-1}.
\]
Fix a small constant \(u>0\). Form monomials
\[
 F_b=\prod_i f_i^{d_i b_i},\qquad
 0\le b_i\le\lfloor uH^2/d_i\rfloor .
\]
Their number \(M\) satisfies
\[
 u^sH\le M\le 1+(2^s-1)uH.
\]
The upper bound follows by expanding the product and using the subproduct inequalities. Choose a separating coordinate \(x\) on \(C\), and \(T=\lfloor c_1u^sH\rfloor\), with \(c_1\) sufficiently small. Bounded \(H\) is covered by the degree bound on the minimizing subset.

**Independence.** The functions \(x^aF_b,\ 0\le a\le T\), are linearly independent. Otherwise take a relation with a minimal number \(r\ge2\) of distinct monomials, written \(\sum_b q_b(x)F_b=0\), \(\deg q_b\le T\). All its terms lie in one Riemann–Roch space of pole degree \(O(T+uH^2)<p\). Hence each proper independent subcollection has nonzero ordinary Wronskian for \(D=d/dx\): at an unramified regular point an adapted basis has distinct vanishing orders less than \(p\), so its leading Wronskian determinant is nonzero.

The Wronskians obtained by omitting one term agree up to sign. Extract \(F_b\) from each remaining column. The entries \(D^k(q_bF_b)/F_b\) have poles bounded by \(T(x)_\infty+kD_0\) for a fixed effective divisor \(D_0\): differentiation and each logarithmic derivative \(Df_i/f_i\) cost only fixed poles. Comparing two omitted columns therefore gives
\[
 \deg(F_b/F_{b'})_\infty\ll rT+r^2.
\]
Independence of the divisors of the \(f_i\) bounds the left side below by a fixed positive constant times \(\max_i d_i|b_i-b_i'|\). Since \(r\le M\), all \(r\) exponent vectors thus fit in a box giving
\[
 r\le\prod_i(1+C uHr/d_i)
 \le 1+r\sum_{j=1}^s {s\choose j}(Cu)^j(r/H)^{j-1}.
\]
For large \(H\), \(r/H=O_s(u)\). Choosing \(u\) small makes the last sum less than \(1/2\), a contradiction.

Now form \(\Psi=\sum_{a,b}c_{a,b}x^aF_b\). For each \(0\le k<T\), impose the rational-function identity
\[
 \sum_{a,b} c_{a,b}\,D^k(x^aF_b)/F_b=0.
\]
The total number of scalar constraints is \(O(T^2)\) by the same pole bound and Riemann–Roch. There are \((T+1)M\) variables, enough for a nonzero solution by the choice of \(c_1\). Independence gives \(\Psi\ne0\). At every incidence point outside a fixed finite set, all \(F_b(P)=1\), so \(\Psi\) vanishes to order at least \(T\). Its pole degree is \(O(T+uH^2)\). Dividing by \(T\) proves (1).

The consequence for Hecke packets is useful: if \(s>1/(2\epsilon)\) and \(B=p^{1-\epsilon}\), the number of points at which **all** the \(f_i\) have multiplicative order \(\le B\) in \(\mathbf F_p^*\) is
\[
 \ll \tau(p-1)^s B^{s/(2s-1)}
 \le p^{1/2-\delta_\epsilon}
 \tag{2}
\]
for sufficiently large \(p\), for some \(\delta_\epsilon>0\). We sum (1) over the possible orders, which divide \(p-1\). The strict exponent inequality also verifies \(H^2<cp\). A fixed finite menu of choices for each \(f_i\) is harmless if every selection has independent divisors.

### 2. Why the 2-Hecke tower produces independent nonsquare parameters

Use \(X_0(2^L)\) with \(L\) fixed but as large as needed. Its points describe cyclic chains of 2-isogenies. For \(1\le j<L\), the \(j\)-th interior vertex has a full level-2 marking from the incoming dual kernel and the outgoing kernel: these are distinct lines. Analytically its Legendre coordinate, up to the usual six transformations, is
\[
 \lambda_j(\tau)=\lambda(2^j\tau).
\]
These are functions over \(\mathbf Q\) on \(X_0(2^L)\).

Take \(j=2,5,8,\ldots\), and at **each** chosen \(j\) independently choose any anharmonic transform \(f_j=g_j(\lambda_j)\). Their divisors are independent. Here is a cusp calculation that also rules out dependencies from Landen identities. Use cusps \(1/2^r\) and divide the order at each cusp by its common source-width factor. In column \(j\) the result is
\[
 \begin{cases}
 b\,4^r/2^j,&r<j,\\
 d\,2^j,&r=j,\\
 a\,2^j,&r>j,
 \end{cases}
\]
Here we have normalized by half the source width, since the widths on $X(2)$ are two. Write $g=\pm\lambda^\epsilon(1-\lambda)^\eta$. The three cusp types are $0,1,\infty$, giving $(b,d,a)=(\eta,-\epsilon-\eta,\epsilon)$, a permutation of $(-1,0,1)$ for every anharmonic transform. In particular **both** $\lambda$ and $1-\lambda$ have a pole at the cusp $1$, even for the transform $\lambda/(\lambda-1)$, where the poles cancel. The local degree factor before width normalization is $\gcd(2^r,2^j)^2/2^j$. The combination of rows $r=j,j-1,j-2$ with coefficients $1,-5,4$ kills every other chosen column, whose three entries are constant or proportional to $4^r$, and leaves $2^j(d-b)\ne0$ in column $j$. Independence persists outside finitely many characteristics for a fixed tower.

For \(p\equiv7\pmod8\), start with the trace-zero packet having rational endomorphism order \(\mathcal O_{\mathbf Q(\sqrt{-p})}\). It exists: \(y^2=x^3-x\) has trace zero and full rational 2-torsion, so \((\pi-1)/2\) is an endomorphism, where \(\pi\) is Frobenius. This element already generates the maximal quadratic order. The ordinary ideal-class action on this **rational endomorphism order** gives \(h(-p)\) rational isomorphism classes; equivalently one can use the classical supersingular Legendre count of Auer and Top. There are \(\gg h(-p)\) distinct starting \(j\)-invariants, since twist multiplicities are bounded. Siegel’s class-number bound gives \(h(-p)=p^{1/2+o(1)}\).

The step about the endomorphism is an isogeny factorization, not a claim about a choice of complex multiplication order: full rational 2-torsion means $\ker[2]\subseteq\ker(\pi-1)$; separability of $[2]$ for odd $p$ makes $\pi-1$ factor through $[2]$. The quotient endomorphism is defined over $\mathbf F_p$ by uniqueness.

Every start has a rational horizontal chain of **any prescribed fixed length**. Indeed \((\pi-1)/2\) has characteristic polynomial \(X^2+X+(p+1)/4\), with distinct roots modulo 2. Its two eigenlines lift over \(\mathbf Z_2\); quotienting along one line gives the chain. The endomorphism descends, so all vertices retain full rational 2-torsion. They remain supersingular. At each vertex at least one anharmonic transform is a nonsquare: if \(\lambda\) and \(1-\lambda\) are both squares, then \(\lambda/(\lambda-1)\) is a nonsquare because \(-1\) is.

Choose \(s>1/(2\epsilon)\) spaced vertices. There are \(\gg h(-p)\) rational chain points from the starts. By (2), only \(O(p^{1/2-\delta_\epsilon})\) can have all their selected nonsquare values of order \(\le p^{1-\epsilon}\), even allowing the transform choices to depend on the point. Every projection to a selected parameter has bounded degree for this fixed tower. Consequently \(\gg_\epsilon h(-p)\) **distinct nonsquare supersingular parameters** have order \(>p^{1-\epsilon}\).

### 3. The other two classes

The quartic in the paper and the Legendre cubic have identical trace. Substituting \(u=x^2\) in the quartic character sum gives
\[
 t_\lambda=-\sum_u\chi\bigl(u(u-1)(u-\lambda)\bigr).
\]

* **\(p\equiv3\pmod8\), admissibility at every sufficiently large \(p\).** Use the ordinary trace-\(4\) packet with \(\pi=2+\sqrt{4-p}\) and order \(\mathbf Z[(\pi-1)/2]\), of discriminant \(4-p\). The ordinary isogeny-class classification gives \(h(4-p)=p^{1/2+o(1)}\) classes with this order. This class-number estimate also holds for nonfundamental discriminants by the order class-number formula. The generator \((\pi-1)/2\) has polynomial \(X^2-X+(p-3)/4\), again split with distinct roots modulo 2. Thus the preceding tower proof applies. Normalizing to a Legendre model can twist the trace to \(-4\); **both signs work**. In fact both group orders are divisible by 8. For nonsquare \(\lambda\), the only nonzero 2-torsion point that can be halved rationally is \((1,0)\), and it can be halved exactly when \(1-\lambda\) is square. Thus \(\chi(\lambda-1)=-1\) and the admissibility interval is \([-5,5]\).

* **\(p\equiv3\pmod8\), supersingularity specifically.** The trace-zero group order is \(4\bmod8\). The same halving criterion applied at \(1\) gives that \(1-\lambda\) is nonsquare for every supersingular Legendre parameter; applying this to \(1-\lambda\) shows \(\lambda\) is nonsquare too. Applying (1) to \(x,1-x\) gives the uniform order bound \(>p^{3/4-\epsilon}\), since \((p^{3/4-\epsilon})^{2/3}<p^{1/2-\epsilon/2}\) and the packet has size \(p^{1/2+o(1)}\). Here 2 is inert in the quadratic order, so this is **not** a case where one may simply repeat the horizontal 2-isogeny argument.

* **\(p\equiv1\pmod8\).** Use trace \(2\) and the ordinary endomorphism order \(\mathcal O=\mathbf Z[\sqrt{1-p}/2]\), of discriminant \(1-p\). All these curves have rational 2-torsion, but neither \((\pi-1)/4\) nor \((\pi+1)/4\) lies in \(\mathcal O\). Hence neither the curve nor its quadratic twist has full rational 4-torsion. Omitting the exceptional \(j\)-invariants costs \(O(1)\) classes. In a Legendre normalization, \(\lambda,1-\lambda\) cannot both be squares: since \(-1\) is square that would give full rational 4-torsion. Exactly two of \(\lambda,1-\lambda,\lambda/(\lambda-1)\) are therefore nonsquares, and any pair has independent divisors. Equation (1) gives \(>p^{3/4-\epsilon}\) uniformly. The selected parameters have trace \(\pm2\) and are in the required interval by Proposition 2.12 of the paper.

There is an odd-Hecke upgrade in the last two cases. If a **fixed** odd \(q\) splits in the packet discriminant \(D=-p\) or \(1-p\), use \(X(2)\) with a cyclic \(q^L\)-subgroup. The two Frobenius eigenlines give rational chains, and full 2-level transports along each isogeny. Arbitrary choices of one anharmonic transform of \(\lambda(q^j\tau)\) per vertex have independent divisors: for each fixed level-2 cusp type and \(r=v_q(c)\), the normalized cusp orders at \(a/c\) are
\[
 s_j q^{2\min(r,j)-j},\qquad s_j\in\{-1,0,1\}.
\]
All three cusp types are available even for $r=0,L$: take $1/(2q^r),\,2/q^r,\,1/q^r$, respectively. Restricting the rows to the selected $j$'s gives a nonsingular square minor: after column scaling its entries are $q^{2\min(r,j)}$, whose consecutive row differences triangularize it with nonzero diagonal. A dependence therefore forces its $j$-th coefficient times $s_j$ to vanish for each cusp type; at least one $s_j$ is nonzero. This proves the $>p^{1-\epsilon}$ bound whenever such a fixed $q$ splits. Taking successively larger **finite** lists of $q$, Dirichlet’s theorem and CRT show the exceptional relative density is zero: the splitting fraction at each $q$ is $1/2$ for $-p$, and $(q-3)/(2(q-1))$ for $1-p$. This density argument is not a uniform small-split-prime theorem.

### 4. Actual primitive roots, including a fixed-index refinement

A nonsquare has odd index in \(\mathbf F_p^*\). Thus if its order exceeds \(p^{1-\epsilon}\) and every odd prime divisor of \(p-1\) exceeds \(p^\epsilon\), it is primitive. Use the following fixed progressions:

| Progression | Packet giving a primitive parameter under that roughness condition |
|---|---|
| \(p\equiv7\pmod8\) | Supersingular, split 2 |
| \(p\equiv11\pmod{24}\) | Supersingular, split 3 |
| \(p\equiv17\pmod{40}\) | Trace \(\pm2\), split 5 |

To get the quantitative infinitude assertion, sift primes in \((X/2,X]\) in each displayed progression by the odd \(q<X^\epsilon\) dividing \(p-1\). No odd prime in the progression modulus is a forced divisor of \(p-1\). For the remaining \(q\) the local sifting density is \(1/(q-1)\), so the sieve product is \(\asymp 1/\log(X^\epsilon)\). Bombieri–Vinogradov gives level \(X^{1/3}\) here. For every fixed \(0<\epsilon<1/10\) the dimension-one lower sieve therefore gives
\[
 \gg \frac{X}{\epsilon(\log X)^2}.
\]
The lower-bound constant can be chosen independently of \(\epsilon\): the sieve parameter is at least \(10/3\), bounded away from 2. The starting threshold in \(X\) may depend on \(\epsilon\). Apply the order theorem with \(\epsilon/2\) and then let the **fixed** \(1/\epsilon\) be arbitrarily large. This proves the stated limit, not merely a bound with one unspecified fixed multiplier.

There is also a way to exempt **3** from the roughness condition in part of the supersingular construction. For \(p\equiv1\pmod3\) and trace zero,
\[
 [\lambda(1-\lambda)]=[2]\quad\text{in }\mathbf F_p^*/(\mathbf F_p^*)^3. \tag{3}
\]
Indeed Frobenius on \(E[3]\) has polynomial \(X^2+1\) over \(\mathbf F_3\), so it acts as a double transposition on the four cyclic lines. It fixes all three pair-partitions. For a short Weierstrass model \(y^2=x^3+Ax+B\), the monic 3-division quartic is \(x^4+2Ax^2+4Bx-A^2/3\); its pair-partition resolvent is
\[
 (z-2A/3)^3+\Delta/27.
\]
Thus \(\Delta\) is a cube. Substitution of the Legendre discriminant \(16\lambda^2(1-\lambda)^2\) proves (3). If 2 is a noncube, exactly two of the three values \(\lambda,1-\lambda,\lambda/(\lambda-1)\) are noncubes: their cubic classes are \(A,B,A-B\) with \(A+B=[2]\ne0\) in \(\mathbf F_3\). For \(p\equiv3\pmod8\) all three are already nonsquares. On an odd split-Hecke tower, choose a noncube at every selected vertex before applying (2). For example, for every sufficiently large \(p\equiv19\pmod{120}\) with 2 a noncube, one gets a primitive supersingular parameter provided only the prime divisors **\(\ge5\)** of \(p-1\) exceed \(p^\epsilon\). Here 5 splits in \(-p\), and 3 actually divides \(p-1\).

### 5. The obstruction at 823 and the global limit

For \(p\equiv7\pmod8\), a nonsquare parameter in the interval **must** have trace zero. The only alternatives by full 2-torsion are \(\pm4\); either would give group order \(4\bmod8\), hence no rational halving of \((1,0)\), so \(1-\lambda\) would be nonsquare. The interval would then be \([-1,1]\), excluding both.

At 823 the obstruction is specifically **index 3 on the entire nonsquare supersingular packet**. The packet consists of \(-1\) and the four inverse pairs with representatives \(286,368,554,691\). Each representative, including \(-1\), satisfies \(z^{137}=-1\bmod823\); hence every one has order dividing \(274\), not \(822\). An exact reproducible certificate, without computing a single primitive-root trace, is
\[
 \gcd\!\left(\sum_{k=0}^{411}\binom{411}{k}^2X^k,\ X^{411}+1\right)
 =(X+1)\prod_{a\in\{145,245,297,585\}}(X^2-aX+1)
 \quad\bmod823.
\]
The first polynomial is the Legendre Hasse polynomial. I computed its coefficients by the binomial recurrence and evaluated it on the field to obtain the packet. Thus a small odd index really can survive all the local conditions; a near-full-order estimate must not be rounded up to primitivity.

[Exact controls for the six cusp transforms, separated-row certificate and Hasse packet](../checks/hecke_trace_parameters.py).

Finally, **even full trace selection would not lower the global factoring exponent via this CRT saving**. Each local union contains one whole \(H_a\), so its density is at least \((p-1)/(2p)\). A squarefree auxiliary modulus at most \(N^{O(1)}\) has \(O(\log N/\log\log N)\) distinct prime factors, since their product is at least their number factorial. A product of constant local-density savings therefore buys only \(N^{-o(1)}\); it cannot buy \(N^{-c}\) for fixed \(c>0\). Moreover §2 does not supply the coefficient compatibility needed for the global search in §3. The unresolved local step is exclusion of small odd indices for an individual parameter at **every** sufficiently large prime, not production of many parameters of near-full order.
