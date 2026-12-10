# A second norm descent returns the planted root

The coefficient does shrink: from a row $X^2-Rs^2=NY^2$ one can replace $N$ by an integer of size $O(N^{1/4})$ in a rational conic. But for all but polynomially many of the exponentially many CRT indices on a typical balanced semiprime, the shortest-vector step returns the *original vector* and the new coefficient is its known square. There is a separate failure even if one chooses a different vector or factors the whole auxiliary discriminant: in the Legendre and form-halving maps below, exactly one projective direction at each hidden prime changes its sign. For halving, every choice of the auxiliary CRT signs admits an efficiently constructed short lift that keeps **both** original signs. I get no positive-density factoring algorithm from these descents.

Throughout, $N=pq$ for distinct odd primes, $n$ is its bit length and $\gamma=2/\sqrt3$. The height and index-count assertions use the construction in [CRT-oriented norm square classes](../claims/crt-oriented-norm-square-classes.md); the projective calculations do not require that sampler. Write $R=d f^2$ with $d$ signed squarefree, $S=sf$ and $u=X/S\bmod N$, so $u^2=d\bmod N$. Charge one complete factorization of $|R|$ for this normalization. For a nonunit take a gcd first. A positive square $R$ in the original CRT row already splits $N$ by the cited height argument. Below $d$ is a nonsquare unit. A primitive integral point on $X^2-dS^2=NY^2$ has $S$ a unit modulo $N$: if $r\mid N,S$, first $r\mid X$, then $r\mid Y$ since $v_r(N)=1$. Thus its slope $X/S\bmod N$ is defined even after cancellation.

## The decreasing coefficient and when it is forced to be a square

Reduce the lattice $a\equiv ub\pmod N$ with squared length $H(a,b)=a^2+|d|b^2$. Its scaled covolume is $N\sqrt{|d|}$. Gauss reduction gives a shortest nonzero vector and hence

$$a^2-db^2=Nm,\qquad 0<|m|\le\gamma\sqrt{|d|}.$$

Neither coordinate vanishes for large $N$ in the stated height range: a vector on either axis has its nonzero coordinate divisible by $N$. Check $\gcd(bm,N)$ (or the two gcds separately). On balanced inputs $|m|=O(N^{1/4})<\min(p,q)$ for large $N$; $N\mid b$ would force $N\mid a$ and violate the length bound. With units, descend to $x^2-dy^2=mz^2$. It is soluble, even with the explicit point

$$\left(\frac{aX-dbS}{N},\frac{aS-bX}{N},Y\right).$$

The entries are integral by the two slope congruences. After factoring $|R|$, even a solver demanding the full factorization of $|m|$ asks for only one more strictly smaller input. The two bit lengths are at most $n/2+O(1)$ and $n/4+O(1)$. With one such pair of calls per node and polynomial local work, the hypothetical recursion tree has $O(\log n)$ depth and polynomial size. This accounting assumes complete factorizations on *arbitrary* smaller integers; a density theorem on balanced semiprimes alone cannot supply them. Repeating a polynomial menu of recursive calls at every level does not have the constant-branch bound.

There is a stronger conclusion for the actual CRT input. In that construction $M=s^2\le 2\ell_1^2\sqrt N$, where $\ell_1$ is the first retained split prime, and $X^2+NY^2\le\gamma M\sqrt N$. The vector $(X,S)$ belongs to the second lattice and satisfies

$$H(X,S)=X^2+|X^2-NY^2|\le 2\gamma M\sqrt N\le 4\gamma\ell_1^2 N.$$

If $H(X,S)<N\sqrt{|d|}$, every independent lattice vector has *greater* length than $(X,S)$: the area of the two vectors is at least the covolume. Let $g=\gcd(X,S)$. Since $S$ is a unit modulo $N$, division by $g$ stays in the lattice, and $g^2\mid NY^2$ gives $g\mid Y$. The only shortest possibilities are then $\pm(X/g,S/g)$. In particular

$$m=(Y/g)^2.$$

This square does not give a second root of $d$ at $N$. It was the right-hand square of the input row before the second reduction.

The strict criterion holds whenever $|d|>16\gamma^2\ell_1^4$. There are only $O(\ell_1^4)$ signed squarefree integers below that threshold in absolute value, and the cited CRT fiber bound gives at most two unit indices per such $d$. Also, on $p,q\asymp\sqrt N$ at most $O(\ell_1^2)$ indices are nonunits. Indeed $0<|X|=O(\ell_1\sqrt N)$ and $0<|Y|=O(\ell_1)$, so only that many pairs can have $p\mid X$ or $q\mid X$. Each pair specifies at most one index: $|Y|<P_i$ at every CRT prime power, so cancelling the common content leaves the slope modulo $\ell_i$, determining its chosen root. Thus among $2^{k-1}$ indices **all but $O(\ell_1^4)$** give the planted square in the second reduction. On the density-one balanced family $k=\Omega(n/\log n)$ and $\ell_1\le n/32$. This is a count on a specified algorithm, not an assumption about independent classes or smoothness.

## What a different Legendre lift can change

The inverse descent from a primitive child point is norm multiplication:

$$ (X',S',Y')=(a x+d b y,\ b x+a y,\ m z), $$

followed by division by the common content. This applies to *any* multiplier with $a\equiv ub\bmod N$, $a^2-db^2=Nm$ and $\gcd(2bdm,N)=1$, not just a shortest one. The set of primes where the resulting slope is $-u$ rather than $u$ has product

$$\gcd(x+uy,N). \tag{1}$$

To check the primitive normalization, at $r\mid N$ lift $u$ to a root $t$ of $d$ in $\mathbb Z_r$. The valuations of $a+bt,a-bt$ are $0,1$. The two child components $x+ty,x-ty$ cannot both be nonunits, by primitivity and $m$ a unit; their product is $mz^2$. If $x+uy\not\equiv0\bmod r$, the plus component of the product is a unit and the slope is $u$. If it vanishes, the plus child valuation is even and at least two, the other is zero, and $r\mid z$. Both parent components and $mz$ are divisible by $r$, with the minus component divisible exactly once. Cancelling changes the slope to $-u$. This proves (1), including the case where both primes divide the raw content. Any child with $0<|z|<\min(p,q)$ keeps both signs.

The child conic is smooth at $p,q$. Exactly one of its $r+1$ projective points, $[-u:1:0]$, flips at $r$. In particular a child uniform on the two local projective conics, independently by CRT, splits the parent with probability

$$\frac{p+q}{(p+1)(q+1)}, \tag{2}$$

rather than $1/2$. For example, with a known child point $(x_0,y_0,z_0)$ whose $z_0$ is a unit, use $(x+y\sqrt d)=(x_0+y_0\sqrt d)(U+V\sqrt d)^2$, $z=z_0(U^2-dV^2)$. On coprime projective parameters the only flipping direction is $U+uV=0$ at that prime: the plus component of the seed is a unit. This parametrization has good reduction there and runs through the smooth conic. The inverse in (1) works without any randomness assumption. In contrast, an independent uniform square root of the *same* $d$ modulo $N$ would have two independent fair sign bits and would split with probability $1/2$. Our public root is planted; randomizing a conic parameter has a different law.

## Halving at the fully factored smaller discriminant

There is a legitimate way to run Bosma–Stevenhagen with the smaller discriminant, so rejecting the algorithm solely because $N$ is unfactored misses a case. Set

$$Q(i,j)=Ni^2+2uij+cj^2,\qquad c=(u^2-d)/N.$$

This is a primitive form of discriminant $4d$, with determinant $-d$. A choice $h^2\equiv N\pmod{|d|}$ gives the square-root certificate in [Bosma–Stevenhagen, Lemma 6.1, (6.2), pp. 305–307](../papers/bosma-stevenhagen.pdf): take $m_0=h$ and $n_0\equiv-u/h\bmod |d|$. The other two congruences $m_0n_0\equiv-u$ and $n_0^2\equiv c$ follow. Such an $h$ exists: after making $(X,S,Y)$ primitive, no prime of the squarefree $d$ divides $Y$ (it would divide $X$ and then $S$), hence $X/Y$ works. The factorization of $d$ permits *every* root choice, not just that one, by local extraction and CRT. There are $2^{\omega_{\rm odd}(|d|)}$ choices, with one dyadic choice if $d$ is even. Computing one specified choice and reducing its ternary completion takes randomized polynomial bit time after the factoring cost; enumerating all is not bounded polynomially by the height estimate.

The completion and Theorems 6.6–6.7 give a unimodular matrix with columns $A,B,C$ such that $Q(i,j)=\Phi(Ai+Bj)$, $\Phi(X,Y,Z)=Y^2-2XZ$. Here is an explicit parametrization using that *actual reduction matrix*. Put $W=A\times B=(h_1,h_2,h_3)$ and

$$L_D(U,V)=D_1U^2-2D_2UV+2D_3V^2,\qquad
 i=L_B,\quad j=-L_A,\quad z=h_3U^2+2h_2UV+2h_1V^2.$$

Expansion gives $Q(i,j)=z^2$ and $h_2^2-2h_1h_3=d$. For example if $(K,H,J)=Ai+Bj$, then $U^2K-2UVH+2V^2J=0$ and $\Phi(K,H,J)=z^2$ by substitution. The lift to the original norm equation is

$$ (X',S',Y')=(Ni+uj,\ j,\ z). \tag{3}$$

For a primitive child $(i,j,z)$, the flipped support after primitive normalization of (3) is exactly $\gcd(j,N)$. For $r\nmid j$ the plus slope follows from (3). If $r\mid j$, the child equation gives $r\mid z$, so $i$ is a unit. Reduction modulo $r^2$ forces $v_r(j)=1$, since $Ni^2$ has valuation one. After dividing by $r$, $(X'-uS')/r=(N/r)i$ is a unit. The normalized slope must be the other root. No parameter with nonzero $|z|<\min(p,q)$ can flip.

For projective $(U,V)$ the parameter formula introduces no common factor at $r\mid N$. Otherwise the nonzero covector $(U^2,-2UV,2V^2)$ kills $A,B$, so is proportional to $W\bmod r$. Its dual discriminant is zero, whereas $h_2^2-2h_1h_3=d$ is a unit. Thus one can test $j$ *before* any normalization. Since $\Phi(A)=N$,

$$ A_1 L_A(U,V)=(A_1U-A_2V)^2-NV^2.$$

If $A_1$ is a unit, the sole exceptional line is the public $A_1U-A_2V=0\bmod r$. If $r\mid A_1$, then $r\mid A_2$, $A_3$ is a unit and the sole line is $V=0$. A proper $\gcd(A_1,N)$ has already split the input. Formula (2) therefore holds for *each* auxiliary certificate, with independent uniform local projective parameters. For $K$ fresh conditionally uniform trials, even if the certificates depend on prior trials, the union bound is $K(p+q)/((p+1)(q+1))$. It does not cover a selector that deliberately concentrates its parameters on one hidden prime's exceptional line.

One can remove randomness from the failure of the short-lift strategy. Since $d$ is nonsquare, $h_3\ne0$ and $z(U,V)\ne0$ for any nonzero parameter. Write

$$z=\frac{(h_3U+h_2V)^2-dV^2}{h_3}.$$

Gauss-reduce the parameter lattice with positive length $(h_3U+h_2V)^2+|d|V^2$ and covolume $|h_3|\sqrt{|d|}$. This gives $0<|z|\le\gamma\sqrt{|d|}$ in polynomial time. Consequently **every auxiliary CRT choice, with either sign of $d$, has a short lift with precisely the planted slope** for balanced large $N$, since $\gamma\sqrt{|d|}=O(N^{1/4})$. In fact every lift meeting that bound preserves the slope. Even if $4d$ has many ambiguous classes and the halvings genuinely differ there, no choice forces a new orientation at $p,q$ in (3).

## Halving at the original determinant instead

There is also a useful sign check on the opposite placement of the coefficient. For $Q=[a,2b,c]$ put $\delta=ac-b^2$, suppose $|\delta|=N$, $\gcd(a,N)=1$, and take a BS certificate $m_0^2\equiv a$, $m_0n_0\equiv-b$, $n_0^2\equiv c\pmod N$. For instance $a=d$ and $b^2\equiv N\bmod |d|$ puts the original norm equation at $\delta=-N$; one uses a form of the sign accepted by the algorithm. Finding a second $m_0$ not globally $\pm$ the first would already split $N$. Keeping the same certificate also pins down the sign of the generic output, not just the square of that output.

In the notation above the adjugate of the ternary completion has last column $(n_0,m_0,\delta)^t$ (choose the actual integral lifts in that column). The matrix of $\Phi$ is its own inverse and has determinant $-1$; as $\det[A\ B\ C]=1$, this says $n_0 A+m_0 B+\delta C=(h_3,-h_2,h_1)$. Thus the parametrizing polynomials satisfy the integer identity

$$z-(m_0 i-n_0j)=\delta L_C(U,V).$$

At $r\mid N$, $z(U,V)$ is a nonzero square times a scalar modulo $r$, in the sense of binary forms: its discriminant is $-4\delta$ and $W$ is primitive. It vanishes at exactly one projective parameter. Away from that parameter $z$ and $m_0i-n_0j$ have the same sign, i.e. their ratio is $+1$. At the exceptional parameter, $z\equiv ai+bj\equiv0\bmod r$ because $m_0$ is a unit and $a\equiv m_0^2$. Now

$$(ai+bj)^2-a z^2=-\delta j^2$$

gives $r\mid j$ and then $r\mid i$. Unimodularity shows $L_C$ is a unit since $L_A,L_B$ vanish on the nonzero covector. The displayed difference has valuation exactly one. After cancelling the common $r$, the two sides are opposite nonzero roots of the same square. Thus the support of the normalized sign change is $\gcd(z(U,V),N)$, not fresh independent local coins from the ternary reduction. This statement concerns extracting the modular root through a represented square. It does not assert that every class-group computation on the output is useless.

### Comparing the half itself to the known half

For an odd represented root there is a sharper class statement. Let $D_0=-\delta=\pm N$ and let the primitive target $Q$ represent $s_0^2$ at a primitive vector $(i_0,j_0)$, where $s_0>0$ and $\gcd(s_0,2N)=1$. Suppose $s_0\equiv m_0i_0-n_0j_0\bmod N$ for the certificate used by the halving. A unimodular substitution with first column $(i_0,j_0)$ writes $Q_*=[s_0^2,2b_*,c_*]$. Its explicit known half is $H=[s_0,2b_*,s_0c_*]$ by [BS, Lemma 2.4 and the paragraph following, p. 288](../papers/bosma-stevenhagen.pdf); $\gcd(s_0,2b_*)=1$. The half $P$ produced by Theorem 6.7 differs from $H$ only by the following public classes: $[-1,0,D_0]$ in the real case, and $[2,2,(1-D_0)/2]$ when $D_0\equiv3\bmod4$. In particular the difference cannot supply a previously unknown ambiguous class. This applies directly to a unit CRT row with odd $R$: use primitive $(X,S,Y)$, $a=d$, $b\equiv X/Y\bmod |d|$, $i_0=(X-bY)/d$, $j_0=Y$, $s_0=S>0$ and $m_0=u$. Here $S$ is odd, and a common divisor of $i_0,j_0$ would divide $s_0$ and the original triple. The condition on the sign follows from $ai_0+bj_0=X$. The even-$s_0$ case is not part of this class comparison.

Here are the sign and content details of the proof. To use the *proper* composition $P^2=Q$ rather than its conjugate, the quadratic output triple $(I,J,P(U,V))$ from [BS, pp. 308–309](../papers/bosma-stevenhagen.pdf) can be written as follows. In both cases $I=L(B)$, $J=-L(A)$. If $h_1$ is odd take $L(D)=D_3U^2-2D_2UV+2D_1V^2$ and $P=[h_1,2h_2,2h_3]$. Otherwise take $L(D)=D_1U^2+2D_2UV+2D_3V^2$ and $P=[h_3,-2h_2,2h_1]$. The signs can also be checked from Lemma 2.8 by taking the three $2\times2$ minors of the two coordinate rows. In either convention

$$P(U,V)-(m_0 I-n_0 J)=\delta L(C).$$

Projectively this map is an invertible rational linear transformation of the degree-two Veronese parametrization: on $(U^2,\pm2UV,2V^2)$ the three rows are $B,-A,n_0A+m_0B+\delta C$, with the same optional coordinate reversal on each. Their determinant is $\pm\delta$. The image is the smooth conic $Q(I,J)=P(U,V)^2$, so our rational point has a coprime integral preimage $(U,V)$. For some nonzero integer $k$ the output triple is $k(i_0,j_0,s_0)$. An odd prime outside $N$ cannot divide $k$ by the determinant. No prime of $N$ divides $k$: it would be the exceptional direction just proved to give the *opposite* normalized sign. At 2 the row transformation is invertible, so the common 2-content is exactly that of $(U^2,2UV,2V^2)$, either 1 or 2. Hence $|k|\in\{1,2\}$.

Transform the parameter basis to have first vector $(U,V)$ and the target basis to have first vector $(i_0,j_0)$, both in $\mathrm{SL}_2(\mathbb Z)$. The proper bilinear composition now has coordinate columns $v_1=(k,0),v_2=(e,f),v_2,v_3=(g,h)$, for the four products of the two input coordinates. By BS (2.6)–(2.7), the new leading coefficient of $P$ is $\det(v_1,v_2)=kf$, also equal to $ks_0$; its middle coefficient is $\det(v_1,v_3)=kh$. The target middle coefficient is $2b_*=kh-2ef$. Thus $P$ has a representative with leading coefficient $ks_0$ and middle coefficient $2b'$ where $b'\equiv b_*\bmod s_0$. For $|k|=1$, changing the middle coefficient of $H$ by a multiple of $2s_0$ identifies the positive-leading form. Negating its leading and trailing coefficients, if needed in the real case, is composition with $[-1,0,D_0]$ by the concordant-form formula. For $|k|=2$, $b'$ must be odd and $D_0\equiv3\bmod4$: otherwise $(b'^2-D_0)/(2s_0)$ is even and $P$ is imprimitive. The positive-leading form is precisely the concordant product of $H$ and $[2,2,(1-D_0)/2]$, both shifted to middle coefficient $2b'$; the leading coefficients $2,s_0$ are coprime. The same public real sign handles $k<0$. Both displayed corrections square to the principal class.

Two consequences address choices in the halving algorithm itself:

* Two runs on the *same* form with the same certificate, up to global sign, can only differ by those public classes, even without an odd square supplied in advance. Take the first run's proper parametrization. The leading coefficient of its $P$ is odd (BS Theorem 6.7); among $(U,V)=(1,0),(1,2),(1,4)$ the values are all odd and at least one is a unit modulo $N$. The three directions are distinct at each odd prime, and each prime excludes just one. The raw triple at that parameter is primitive by the determinant and 2-content argument. Change its overall sign to make $s_0>0$ and apply the comparison to both runs. If the certificate is globally negated, use $(-i_0,-j_0,s_0)$; negating both columns of the target change of basis leaves $Q_*$ unchanged.
* For an odd $R$ in the CRT row, changing the signs of the roots of $N$ at primes of $d$ gives no new odd ambiguous class by comparing the resulting halves. Start with $b=X/Y\bmod |d|$, let $b'$ be any other root, and let $e\mid |d|$ be the positive product of the primes where the sign changed. For $Q_{b'}=[d,2b',(b'^2-N)/d]$ an explicit square representation with the same planted target certificate is

$$i'=\frac{e(X-b'Y)}d,\qquad j'=eY,\qquad s'_0=eS.$$

Here $|d|/e\mid X-b'Y$. A prime of $e$ cannot divide $i'$ since there $X-b'Y\equiv2bY\ne0$; a common prime outside $e$ would divide $Y,S,X$. Thus the representation is primitive, with odd $s'_0$ coprime to $N$. Moreover those explicit known halves have exactly the expected translation, without an unaccounted ambiguous factor. Write $I(l,t)=(l,t+\sqrt N)$ in $\mathbb Z[\sqrt N]$ for $t^2\equiv N\bmod |l|$. At the odd unramified primes of $d$, exchanging a sign exchanges conjugate ideals, so $I(d,b')=(e)I(d,b)I(e,b)^{-2}$. Put $\lambda=X+Y\sqrt N$. The target basis change used to construct $H$ gives the ideal identity

$$I(S,b_*)^2=I(S^2,b_*)=(\bar\lambda/d)I(d,b).$$

Indeed the first basis element $\lambda$ scales to $S^2$ and the second to $b_*+\sqrt N$ by determinant one; squaring the primitive norm-$S$ ideal gives the norm-$S^2$ ideal since $(S,2N)=1$. For the new root, $\lambda'=e\lambda$. The same identity now gives $I(eS,b_*')^2=(\overline{I(e,b)}I(S,b_*))^2$. Both ideals are integral of odd norm coprime to $N$. They are equal, by unique ideal factorization away from the conductor (which divides 2) and trivial local components at 2. With positive leading coefficients this is the exact proper-class translation by $\overline{I(e,b)}$. Thus even after aligning and subtracting the public sign-change ideals across different $Q_{b'}$, the only possible discrepancies between the BS halves are the two public corrections above. The computation of $e$ and these forms from a specified branch costs polynomial time once $d$ is factored; it does not enumerate the branches.

The same comparison *between branches* needs no originally odd $S$ if one starts with a single BS run and $Q_b$ is primitive. Generate an odd square point from that run as above, now also imposing $j_0\not\equiv0$ at each odd $\ell\mid d$. On parameters $(1,2t)$, $j_0=-L(A)$ excludes at most one $t\bmod\ell$: the binary form has discriminant $4d$ and $A$ is primitive. Select an allowed residue at each known $\ell$ and combine them by CRT to $t_0\bmod L$, $L$ the product of these primes. Try $t=t_0,t_0+L,t_0+2L$ to avoid the two unknown exceptional directions at $N$. This yields a primitive $X_0=d i_0+b j_0$, $Y_0=j_0$, $S_0=s_0$ for the preceding argument; a common prime outside $d$ would divide $i_0,j_0$, an odd prime inside $d$ cannot divide $j_0$, and $S_0$ is odd. Only odd primes enter $e$ even when $d$ is even, since there is only one root modulo 2. The computation compares subsequent branches to the first; it does not assert that an originally even represented square gives the half $[S,2b_*,Sc_*]$. If $Q_b$ is imprimitive it is not an input to BS Theorem 6.7.

The [theta/genus reduction](../claims/theta-bit-genus-generation.md) needs individual orders of classes at the **target** discriminant. The preceding halvings at $4d$ do not compute those orders. As another possible transfer, [Stevenhagen, Rédei reciprocity, Theorem 1.1](https://arxiv.org/html/1806.06250v2#S1.Thmtheorem1) identifies permutations of a trilinear symbol when all pairwise Hilbert symbols are trivial at every place and the three field discriminants have gcd one. At an admissible positive third argument $N=pq$, its definition gives the *product* of the local Artin signs at $p,q$; when the two individual triples are admissible this is $[a,b,p][a,b,q]$. Swapping arguments may calculate that product at factored auxiliaries. It does not return a root with one prescribed sign at $p$ and the opposite sign at $q$. Ordinary Jacobi reciprocity has the same product issue. This observation rules out no use of many correlated symbols with a separate decoder.

## Finite checks and remaining scope

[Standalone script](../checks/genus_descent_dec05.py), `python3 checks/genus_descent_dec05.py`, CPython 3.14.8, standard library. The $N=91$, $d=30$ fixture uses a *nonparallel* multiplier $(-36,5)$, yielding the nonsquare child $m=6$. Exactly 20 of 112 projective parameter pairs split, with the factor predicted by (1) in every case. For each of four distinct auxiliary root certificates at $|d|=30$, exact unimodular halving matrices gave 20/112 mixed lifts on $N=91$ and 40/432 on $N=391$, $d=-30$. All eight short lifts kept the original slope. The check separately covers the ramified sign formula at the primes 3 and 5. On $N=1000036000099$, 11 CRT rows met the strict covolume test; the second reduction returned the planted square in all 11. These small instances check cancellations and signs, not asymptotic frequencies.

The class comparison used 120 primitive points with the planted certificate. The raw signed contents were $-2,-1,1,2$; all 60 positive-definite comparisons also agreed by independent reduced-form calculation. For $d=15,-15$ the script checked eight integral ideal equalities for the changed auxiliary signs, by containment and exact lattice index rather than a modular-root comparison.

The open case for these maps is an input-dependent choice of a *large* child point or parameter that concentrates at exactly one local exceptional point, or a class invariant used without mapping back through a represented square. Factoring $d$ makes its private CRT choices public but gives neither mechanism. A more promising next test than enumerating further short halves would have to specify how it biases that concentration and charge the number of parameter and recursive calls.

These statements assume a public slope for the *same* radicand at the target modulus. A masked relation $w^2=tA\bmod N$ for a sealed square $t$ does not supply a planted root of $A$ alone. In particular the shortest-vector collapse for the original CRT sampler is not an obstruction to compressors with that different input law.
