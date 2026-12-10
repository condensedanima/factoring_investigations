# Four arithmetic winding marks from a compact principal generator

On a Blum input $D=N=pq$ with $3\nmid N$, the Dedekind eta multiplier distinguishes four consecutive lifts of **every** sufficiently distant principal sample. It can be computed in polynomial time in $\log N+\log k$, including on the negative-norm branch, without a continued fraction of the expanded generator. Two positive unit windings always add $12\bmod24$ to the mark; one adds either $6$ or $18$. The full integer behind this congruence has nonzero period, but the compact calculation below does not evaluate it.

The mark alone does not recognize a useful square norm. At $N=437$, binary index $6$, the signed norm is $4$ and the mark is $6$, exactly the mark of one fundamental period. The ramified mask is $2$, the uninformative square root. At a repeated ideal the *relative* mark does distinguish odd winding, but there the two independently transported masks already split. The [conductor reflection](2026-12-08-wide-winding-coupling.md) supplies an ideal partner, not such an independent evaluation.

## The period on an integral frame

Write $z=x+y\sqrt D$, $(z)=I=(h,s+\sqrt D)$, $h=|\mathrm{Nm}(z)|$, and $H_I=\left(\begin{smallmatrix}h&s\\0&1\end{smallmatrix}\right)$. Let $C(z)=\left(\begin{smallmatrix}x&Dy\\y&x\end{smallmatrix}\right)$. Put
\[
 U(z)=\operatorname{diag}(\operatorname{sgn}\mathrm{Nm}(z),1)H_I^{-1}C(z)\in\mathrm{SL}_2(\mathbb Z).
\]
The extra sign preserves the bottom row $(y,x)$. Orient $z_+>0$. On the [binary principal path](2026-12-07-compact_infrastructure_binary.md), $\tau(z)=\tfrac12\log|z_+/z_-|=k\omega+O(\log D)$ with $\omega\ge\log2$ for the seed used there. Thus $x,y>0$ at all sufficiently distant indices, regardless of the sign of the norm.

For $V=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$, $c>0$, use the normalization
\[
 F(V)=\Phi(V)-3=(a+d)/c-12s(d,c)-3,
 \qquad \kappa(z)=F(U(z))\pmod{24},                                      \tag{1}
\]
where $s$ is the ordinary Dedekind sum. In this sector the eta multiplier is $\exp(\pi i F/12)$. The integral Rademacher product rule subtracts $3\operatorname{sgn}(c_Vc_Wc_{VW})$ from $\Phi(V)+\Phi(W)$. Thus $F$ adds exactly if all three lower-left entries are positive. See Rademacher and Grosswald, *Dedekind Sums*, and the [eta transformation formula](https://dlmf.nist.gov/23.18). For a general positive-trace hyperbolic matrix the homogeneous symbol is $\Psi(V)=\Phi(V)-3\operatorname{sgn}(c_V)$; no trace condition on the sample $U(z)$ is needed in (1).

Let $\epsilon=X+Y\sqrt D>1$ be the fundamental positive unit and $\Gamma=C(\epsilon)$. Since the ideal stays fixed, $U(z\epsilon^j)=U(z)\Gamma^j$. Its bottom row is positive for $j\ge0$. In particular
\[
 F(U(z\epsilon^j))=F(U(z))+jS,\qquad S=F(\Gamma).                        \tag{2}
\]
There is a public congruence for $S$. The character of $\eta^2$ (weight one) is the abelianization of $\mathrm{SL}_2(\mathbb Z)$, with exponents $T\mapsto1$, $S_0=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\mapsto-3$ in $\mathbb Z/12$. Its exponent at $c>0$ is $F\bmod12$. For $m=3,4$ its reduction modulo $m$ factors through $\mathrm{SL}_2(\mathbb Z/m)$. Indeed imposing $T^m=1$ in the projective presentation gives the spherical triangle groups $(2,3,m)$ of orders $12,24$, respectively. The corresponding special linear quotients have at most twice these orders and already surject onto the finite matrix groups of orders $24,48$.

Here $\Gamma\equiv-I\pmod4$ by [the Blum unit calculation](2026-12-08-wide-winding-coupling.md#the-unit-at-4), so $S\equiv-6\equiv2\pmod4$. At $3\nmid D$ its image belongs to an étale norm-one torus of order $2$ or $4$; the exponent modulo $3$ vanishes. Hence
\[
                 S\equiv 6\pmod{12}.                                    \tag{3}
\]
This proves nonvanishing without a class number assumption. The projective modular group's abelianization, of order six, actually kills this unit. The positive lift matters. Modulo $24$, (2) distinguishes $j\bmod4$ for any fixed sample, up to reversing the direction when the sign of $S\bmod24$ is unknown.

## Recovering the extra Jacobi sign

First, the path allows ordinary modular evaluation at **any** polynomial-bit modulus $m$, even one sharing prime factors with an intermediate divisor. At a join the new integral generator is, up to sign, $\bar\gamma z_1z_2/(cM)$, where $c$ is the content, $M$ the norm of the primitive product ideal, and $\gamma$ the small reducing vector in the binary evaluator. For each digit combine the square, the optional multiplication by the fixed seed generator, and both reducing factors. Orient the small multiplier at its first embedding. This gives a chain
\[
 z_0=1,\qquad z_i=(s_i+t_i\sqrt D)z_{i-1}^2/d_i,\quad d_i>0,             \tag{4}
\]
with polynomial-bit coefficients. Every $z_i$ generates an integral primitive ideal. Start with modulus $m\prod_i d_i$. At step $i$ calculate the two numerator residues and divide them and the running modulus by $d_i$. The division is exact at the current precision. **Each divisor occurs just once in the guard modulus**, not once per leaf of the expanded squaring circuit. Its bit length is polynomial. In particular $z\bmod24h$ gives $U(z)\bmod24$ by ordinary integer division. This argument uses the integral intermediates of (4), not an arbitrary straight-line program with division.

For $c,d>0$ the classical Jacobi version of the eta formula is
\[
 F(V)\equiv (a+d)c-bd(c^2-1)+
 \begin{cases}
 -3c+12[(d/c)=-1],& c\text{ odd},\\
 3d-3-3cd+12[(c/d)=-1],& c\text{ even}
 \end{cases}\pmod{24}.                                                  \tag{5}
\]
The symbols in parentheses are Jacobi symbols. The challenge is the sign whose **two arguments** can each have exponentially many bits. Here is a way to evaluate it using only the last square in (4).

For a primitive signed pair define $J(x,y)=(y/|x|)$ if $x$ is odd and $J(x,y)=(x/|y|)$ otherwise. Switching the odd denominator when both entries are odd costs just quadratic reciprocity. Write $a+b\sqrt D$ for the penultimate generator and take $a,b>0$ for now. On the unit branch $(a,D)=1$ and $(a,b)=1$. Its primitive square pair is
\[
 (u,v)=(a^2+Db^2,2ab)/g,\qquad g=2\text{ if }ab\text{ odd, else }1.
\]
Indeed no odd prime divides both entries and $D\equiv1\pmod4$ settles the factor at two. In either case $u$ is odd. Quadratic reciprocity gives
\[
 J(u,v)=\left(\frac aD\right)
 \begin{cases}
 1,&a\text{ odd},\ b\text{ even},\\
 (2/D),&a\text{ even},\ b\text{ odd},\\
 (2/(ab))(-1)^{((ab-1)/2)((u-1)/2)},&ab\text{ odd}.
 \end{cases}                                                            \tag{6}
\]
For the last case use $2u\equiv Db^2\pmod a$ and $2u\equiv a^2\pmod b$ before interchanging numerator and denominator. In the first two cases $u\equiv1\bmod4$. Interchanging at the odd parts of $a,b$ gives $(a/D)$ by $u\equiv Db^2\bmod a$ and $u\equiv a^2\bmod b$. At the even argument the Kronecker symbol at $2$ changes sign if that argument is $2\bmod4$ (its square adds $4\bmod8$); this cancels the same sign in $(2/u)$. The remaining factor is $(2/D)$ only when $a$ is even. Thus (6) needs just $a,b\bmod8D$.

It remains to transport $J$ by the small integer matrix $B=C(s_i+t_i\sqrt D)$ and divide by the positive content to get the last primitive pair. The following elementary observation also works for matrices unrelated to a quadratic field. Write $B*P=BP/\gcd((BP)_1,(BP)_2)$. For $d_*=|\det B|>0$, the sign ratio
\[
                         J(B*P)/J(P)                                     \tag{7}
\]
is determined by $P\bmod 8d_*^2$ and by the signs of polynomial-bit linear forms in $P$ arising in an ordinary Euclidean factorization of **$B$**.

To prove it, reduce the first column of $B$ by integral shears and swaps. The upper triangular remainder $\left(\begin{smallmatrix}g&b\\0&d\end{smallmatrix}\right)$ is $\operatorname{diag}(1,d)T^b\operatorname{diag}(g,1)$. Swaps and sign changes in a primitive pair use only signs and residues modulo four. For a shear $x'=x+ny$ with $y$ odd, use denominator $|y|$ before and after. If $y=2^t s$ is even, $s$ signed odd, reciprocity at the odd denominators $x,x'$ cancels the factors $(x/|s|)=(x'/|s|)$. Apart from the real sign $(-1)^{([x<0]+[x'<0])[y<0]}$, the ratio is
\[
 ((2/|x|)(2/|x'|))^t(-1)^{((s-1)/2)((x'-x)/2)}.
\]
It is one for $4\mid y$; for $t=1$ it needs only residues modulo eight. A zero coordinate in a primitive pair leaves only $0,\pm1$ to handle. To scale the first entry by a positive $l$, first divide $y$ by $e=(l,y)$, then multiply $x$ by $l/e$. These separate multiplications or exact divisions are by small integers coprime to the other coordinate. If that coordinate is odd, multiplicativity at its denominator and reciprocity for the small factor give the change from its residue modulo $8l$ and its sign. If it is even, the changing coordinate and its multiplier are both odd, and multiplicativity in the denominator gives the answer directly. Negative diagonal signs are separate. The product of the contents removed in the factorization divides $d_*$; hence the initial modulus in (7) leaves at least $8d_*$ after these divisions. No factorization of $d_*$ is used.

For completeness (7) can be implemented without branching on any enormous signed integer. Let $H$ bound coefficients of all intermediate row forms. Multiply $1+|q|$ over the Euclidean shears and $1+|g|,1+|b|,1+|d|$ from the triangle to obtain such an $H$ of polynomial bit length. For $j=\lfloor k/2\rfloor$ larger than a constant times $\log H+\log D$, the two entries of the penultimate generator are positive and
\[
 u/v=\sqrt D\,(1+e^{-4\tau})/(1-e^{-4\tau}),\qquad \tau=j\omega+O(\log D).
\]
Every nonzero $r\sqrt D+s$ with $|r|,|s|\le H$ has magnitude at least $1/(H(1+\sqrt D))$. All required row signs therefore agree with those at $(\sqrt D,1)$. For smaller $j$ the elements themselves have polynomial bit length and can be expanded. The same handles small indices outside the $c,d>0$ sector using the signed Dedekind formula.

One can compute (7) on a short surrogate. Set $m=8d_*^2$. Lift $P\bmod m$ to a primitive $(x_0,y_0)$ with $y_0$ its positive residue representative. Remove by repeated gcd all primes dividing $m$ from $y_0$, leaving $t$; choose $x_0$ with the prescribed residue and $x_0\equiv1\bmod t$. This gives $(x_0,y_0)=1$. Take $h_0=8(D+1)H^2$, $s_0=\lfloor h_0\sqrt D\rfloor$, and set
\[
 P_0=(x_0,y_0)+m|x_0h_0-y_0s_0|(s_0,h_0).
\]
This is an integral determinant-one transvection of the lift (choose the sign of the linear functional $(h_0,-s_0)$). It preserves primitivity and the residue. Its slope differs from $s_0/h_0$ by at most $1/h_0^2$, so it has every required real sign. Now compute $J(B*P_0)J(P_0)$ by ordinary Jacobi symbols and multiply by (6). By (4) all required residues of the original $P$ are available. This proves polynomial bit cost for (1) at exponentially distant samples. In particular the argument does **not** call the Rademacher product rule on rational matrices in the squaring update.

Equations (5)–(7) identify what the extra bit measures. On this distant branch the Jacobi sign in (5), divided by an explicitly computable sign depending on $D,B$ and the penultimate pair modulo $16|\det B|^2$, is **exactly** $(a/D)$, the Jacobi symbol of the penultimate ramified mask. Indeed the residue supplies the factor at two in (6), the primitive square pair modulo $8|\det B|^2$, the transport (7), and the switch of odd denominator for (5). All real row signs are fixed as above. The remaining polynomial in the entries of $U$ uses only $U\bmod24$. In particular the sign can be noncongruential as a function of the final integral frame while giving no independent mask in the last binary square. This statement does not require factoring the comparison determinant or $D$.

## What cannot be lifted by the same rule

Already a single HNF comparison $H=\left(\begin{smallmatrix}h&s\\0&1\end{smallmatrix}\right)$ with $h>1$ satisfies $HTH^{-1}=T^h$. The homogenization of the integral Rademacher function takes value $1$ on $T$, so it cannot extend with bounded defect to the group generated by $H$ and $\mathrm{SL}_2(\mathbb Z)$. In the squaring-shaped expression take $A=H^{-1}$ and $U=T^{hn}$: $AUHU=T^{(h+1)n}$ differs from the predicted $2\Phi(U)$ in Rademacher value by $(1-h)n$. This is a counterexample to a rule based on the matrix types alone, not a claim that these parabolics occur on the principal path.

A bounded-defect real cocycle on the full rational comparison group cannot give a nonzero homogeneous Pell period. In $\mathrm{GL}_2^+(\mathbb Q)$ the matrix $C(1+\sqrt D)\operatorname{diag}(1,-1)$ conjugates $\Gamma$ to $\Gamma^{-1}$ and has determinant $D-1$, a unit even at all primes of $N$. A homogeneous real quasimorphism is invariant under conjugacy and negates on inverse. On the full projective rational group even a conjugacy-invariant power-homogeneous function into an abelian group vanishes on $\Gamma$: the projective class is the square of $C(1+\epsilon)$, and the *same* conjugation inverts that square root projectively. The square root need not be invertible at $N$, so the latter torsion statement is not asserted after that restriction.

Passing to a finite level does not repair a real bounded-defect extension on unrestricted denominators away from that level. Let $M$ include the level and $N$, $A=\{a/b:(b,M)=1\}$, and suppose the domain contains the principal congruence kernel $K(M)\subset\mathrm{SL}_2(A)$. A homogeneous real quasimorphism is zero on every $T(x),L(x)$ with $x\in MA$ (upper and lower transvections). Conjugation by $\operatorname{diag}(1+M,(1+M)^{-1})$ or its inverse takes each to its $(1+M)^2$ power. Every matrix in $K(M^2)$ has a unit upper-left pivot $u\equiv1\bmod M^2A$, so elimination gives two level-$M$ transvections and $\operatorname{diag}(u,u^{-1})$. Write $u=1+xy$, $x=M$, $y=(u-1)/M$. The diagonal is $L(-y/u)T(x)L(y)T(-x/u)$. The quasimorphism is bounded by five defects on the entire subgroup and hence vanishes there. Every integral period in the domain has a power in $K(M^2)$. This excludes computing independent real slopes by *such extensions*, not algorithms specialized to the actual principal orbit or a smaller denominator group.

Nor is the Hecke trace at two an independent real period. Take the three maps $A_i z=2z,z/2,(z+1)/2$. From the $q$-product, $\prod_i\Delta(A_i z)=-\Delta(z)^3$. A positive hyperbolic $\Gamma$ permutes the three left cosets. For each cycle of length $e$ pick one representative $A$; then
\[
                \sum_{\rm cycles}\Psi(A\Gamma^e A^{-1})=3\Psi(\Gamma).
\]
Indeed take the analytic logarithm of $\Delta$ on the upper half-plane in the product identity. The imaginary log increment under $V^n$, divided by $2\pi n$, tends to $\Psi(V)$ by the log-eta transformation: the argument of $c_nz+d_n$ stays bounded. Take $n$ through common multiples of the cycle lengths. Each term of a cycle contributes its conjugacy-invariant period divided by $e$. The identity controls the sum, not a single rationally transported frame.

A primitive unit need not have primitive homology even on the full level-two cover. Let $m=4r+1\ge5$, $D=m^2-4$, and $X=T^2$, $Y=L(2)$, the free generators of $\Gamma(2)/\{\pm I\}$. In the order with half-integers the least positive norm-one unit is $(m+\sqrt D)/2$ by minimality of its radical coefficient; the first power in $\mathbb Z[\sqrt D]$ is its cube. Its matrix in the latter order has diagonal $(m^3-3m)/2$ and lower-left entry $(m^2-1)/2$. Up to global sign it has the word
\[
 X^{2r}(YX^{-1})^{r-1}YX^{-2}(YX^{-1})^{r-1}YX^{2r}.
\]
Multiplication verifies the identity using $(YX^{-1}+I)^2=0$. Its two homology coordinates are $(2r,2r)$. The family consists of composites $(m-2)(m+2)$, not necessarily semiprimes, and includes the Blum examples $77$ and $437$. This disproves automatic primitivity, not every possible input-dependent polynomial-bit multiple of the gcd. For example the two level-two coordinates and the original Rademacher slope on the Blum input $1349=19\cdot71$ are $(28,28,126)$, with joint gcd $14$ (Euclidean reduction using $X,Y$ on the unit with scalar $2039180665951$). An argument extracting $R/g$ from several *real* slopes would still need control of $g$; (3) alone gives only its possible factor at two.

## The class number formula counts more than the principal geodesic

For the **maximal** real quadratic order of fundamental discriminant $pq=(-p)(-q)$, the Meyer–Hirzebruch partial zeta formula writes a narrow-class value at zero as its period sum $\sum_i(b_i-3)/12$ in minus-continued-fraction notation. This is the homogeneous Rademacher period divided by $12$, with a common orientation convention. See [Zagier, *Nombres de classes et fractions continues*](https://www.numdam.org/item/AST_1975__24-25__81_0/). Kronecker's genus factorization gives, for the genus character $\chi$ of $(-p)(-q)$,
\[
 \sum_{C\in\mathrm{Cl}^+}\chi(C)\zeta(0,C)
 =L(0,\chi_{-p})L(0,\chi_{-q})
 =\frac{4h(-p)h(-q)}{w(-p)w(-q)},
\]
where $w$ counts roots of unity. It is the **sum over narrow classes** that factors. If the ordinary real class number is one, there are just two narrow classes (there is no norm-minus-one unit). Their partial zeta values are opposite since $\zeta_K(0)=0$; the nontrivial genus character separates them. In this case the absolute principal period is $24h(-p)h(-q)/(w(-p)w(-q))$. Outside this hypothesis additional terms can change it; changing the real order can change it again.

For $473=11\cdot43$ both imaginary class numbers are one. In the maximal basis $1,(1+\sqrt{473})/2$ the least positive unit has matrix $\left(\begin{smallmatrix}83&944\\8&91\end{smallmatrix}\right)$ (in $t^2-473v^2=4$ the first positive $v$ is $8$). Its period is $18$, not the class-number-one prediction $6$. The same unit in the integral-radical order has period $42$. Neither a factored genus sum nor a maximal-order period can generally be substituted for the $S$ in (2).

[Standalone check](../checks/rademacher_winding.py): `python3 checks/rademacher_winding.py` on Python 3.14.8 compared the compact mark with exact expanded Dedekind sums at 25 sampled indices; seven other paths gave earlier gcds. At $D=3953$, $k=2^{80}+14$, the signed norm was $-31$ and the compact mark was $22$. Three successive shifts by the separately computed control unit gave $16,10,4$, without expanding any of the four generators. These finite checks test the arithmetic, not a factoring success probability. Reading the finite mark at increasingly distant indices does not give the unwrapped slope $S/R$ by division, and no inverse-polynomial splitting rate follows here.
