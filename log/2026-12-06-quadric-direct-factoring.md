# Direct factoring through the five-variable feasibility: the degeneracy wall

Scope: can the unconditional five-variable zero finder ([[unconditional-five-variable-isotropy]]) be steered to return a factor of an odd $N=pq$? Inputs read: that claim, [[fixed-witt-space-factoring-hardness]], [[prescribed-square-prime-pair-compression]] and [the joint-ray note](2026-12-06-joint-ray-norm-packets.md). Result of this session: **no crossing was found.** What is recorded below is the exact mechanism that kills every single-quadric attempt, a toy model that isolates it, and the kill test for each suggested route.

Labels: **[H]** hand proof written here, not machine-checked. **[C]** checked by the scripts named. **[INFERENCE]** argued but not proved.

## 1. The wall

For each attempt below, the factor-revealing zeros of the proposed five-form turned out to be exactly the nontrivial solutions of one **binary quadratic congruence modulo $N$**,

$$x^2\equiv D\,y^2 \pmod N,$$

with $D$ of one of two kinds:

* **Root-aligned** ($D$ has a root we know: $D=M$ with private $v^2\equiv M$, or $D=1$). Trivial solutions are $x\equiv\pm v\,y$, $y$ arbitrary, and $x\equiv y\equiv0$. The lattice built from the known root is an *aligned lattice*; all its zeros are trivial.
* **Jacobi-anisotropic** ($\left(\frac{-D}{N}\right)=-1$). Modulo the hidden prime where $-D$ is a nonresidue the only solution is $x\equiv y\equiv0$; a nontrivial solution has $\gcd(x,N)$ a proper factor. There is no known root to build a lattice from.

In both kinds every normalization that a lattice-based zero finder can construct realizes only the trivial solutions. [INFERENCE] This is proved here for three families and argued in general in §5.

## 2. Root-aligned family: forced degeneracy

**Lemma [H].** Let $N$ be odd, $m=kN$ ($k\in\{1,2\}$), $\gcd(M,m)=1$, and $F=\operatorname{diag}(1,m,-M,m,m)$ on $\mathbb Z^5$. Every lattice produced by step 1 of [[unconditional-five-variable-isotropy]] applied to $F$ is contained in $m\mathbb Z e_1\oplus m\mathbb Z e_3\oplus\mathbb Z^3_{245}$. Consequently every integral zero of $F$ reached through those lattices has $N\mid X$ and $N\mid Z$.

*Proof.* The Smith factors of $F$ are $(1,1,m,m,mM)$. The first nonunit factor is $m$, of index $3$, so $r=2$. The radical of $F$ mod $m$ is $\operatorname{span}(e_2,e_4,e_5)$; its preimage has basis $e_1,e_3,me_2,me_4,me_5$ and the Gram form divided by $m$ is $A'=\operatorname{diag}(1,-M,m,m,m)$. Its Smith factors are $(1,1,1,m,mM)$: the first nonunit factor $m$ now has index $4$, $r=3$. The radical of $A'$ mod $m$ is $\operatorname{span}(me_1,me_3)$ and the nonsingular complement is the identity form on $(e_2,e_4,e_5)$. The procedure takes three radical basis vectors, or those plus one isotropic vector of the complement, so every later lattice lies in $\mathbb Z(me_1)\oplus\mathbb Z(me_3)\oplus\mathbb Z^3_{245}$. Both coordinates $X$ and $Z$ are multiples of $m$. $\square$

So $X^2+kN(Y^2+T^2+U^2)=MZ^2$ is returned only with $N\mid X,Z$, and after division it yields nothing beyond $Y^2+T^2+U^2\equiv0\pmod N$, a congruence the procedure itself solved. This is why $F$ is not the ternary form $T=\langle1,kN,-M\rangle$ in disguise: the algorithm never leaves the degenerate region.

The same happens without normalization. [H] If the border is allowed determinant $d=m^2\cdot 2P$ with a fresh prime $P$, then $\operatorname{adj} C\equiv0\pmod p$ for $p\mid m$, so no $y$ has $w=y^T\operatorname{adj}(C)y$ a unit and the single cyclic glue vector of the claim cannot exist. A non-cyclic glue needs $C$-side vectors $\rho/m$ with $C\rho\equiv0\pmod p$ and $q_C(\rho)\equiv0\pmod{p^2}$. For the border chosen as in the claim, $\rho$ lies in $\operatorname{span}(e_2,e_4,e_5)$ plus border direction, i.e. the glue vectors have their denominators in exactly the $Y,T,U$ coordinates. Clearing them multiplies $X$ and $Z$ by $N$ again.

Over-lattices do not help [H]: over $\mathbb Z_p$, the vectors $x$ with $p^jF(x)\in\mathbb Z_p$ and $p^jB_F(x,\mathbb Z_p^5)\subseteq\mathbb Z_p$ ($j\ge1$) satisfy $x_1,x_3\in p^j\mathbb Z_p$, because $B_F(x,e_1)=2x_1$ and $B_F(x,e_3)=-2Mx_3$ have unit multipliers.

Root-aligned alternative. [H] Using the private $v$, the lattice $\Lambda_v=\{X\equiv vZ\pmod N\}$ in the $T$-space carries $T/N$ integrally with determinant $-kM$, coprime to $N$. Every zero in it satisfies $kNY^2=MZ^2-X^2=N(\cdots)$, so it reproduces $v$ and nothing else. On the quaternary $T\perp\langle kN\rangle$ the aligned lattice has determinant $-Mk^2$ with $M=P_1P_2$ factored, so an algorithm for quaternary forms with factored determinant returns zeros of this lattice, hence aligned zeros. This is consistent with [[fixed-witt-space-factoring-hardness]]: that algorithm returns zeros of the lattice it is given.

## 3. Toy model: a five-form needing no auxiliary prime

This family separates the feasibility mechanism from all prime sampling.

**Proposition [H].** Let $N>1$ be odd and $\Psi=\operatorname{diag}(N,N,N,-1,1)$ on coordinates $(X,T,Y,S,W)$. Write $Q_3=X^2+T^2+Y^2$. Every integral zero satisfies $(S-W)(S+W)=NQ_3$. If neither $S-W$ nor $S+W$ is divisible by $N$, then each has a proper gcd with $N$: a unit on one side would force $N$ to divide the other. For $N=pq$ with distinct primes these gcds are $p,q$ in some order; for arbitrary $N$ they need not be coprime.

**Height correction [H].** Exclude the two evident lines $Q_3=0$, $S=\pm W$. For all remaining zeros the sup-norm height is $|S|$. Put $u=|S-W|$, $v=|S+W|$, so $u,v>0$ and $2|S|=u+v$. With $d=\gcd(u,N)$ one has $d\mid u$, $N/d\mid v$, hence $2|S|\ge d+N/d$. Conversely every $d\mid N$ attains its bound with $(X,T,Y)=(1,0,0)$, $S=(d+N/d)/2$ and $W=(N/d-d)/2$. Thus the minimum off the two lines is exactly $\tfrac12\min_{d\mid N}(d+N/d)$; all minimizers have $uv=N$. The aligned minimum is $(N+1)/2$. For $N=pq$ with balanced distinct primes, the mixed minimum is $(p+q)/2\asymp\sqrt N$, not $\asymp N$. No count supporting the earlier phrase “about half” was established. The feasible-point algorithm below does not approximate this minimum. [Fukshansky–Jeong, Theorem 1.1](https://arxiv.org/html/2409.10867v2#S1.Thmthm1) bounds the height of an existing zero outside a union of finite-index sublattices; it does not give a polynomial-bit-time algorithm to find one.

* **The claim's normalization.** [H] Smith factors of $\Psi$ are $(1,1,N,N,N)$; the radical mod $N$ is $\operatorname{span}(e_X,e_T,e_Y)$, its preimage is $\{S\equiv W\equiv0\pmod N\}$, and the Gram form over $N$ is $\operatorname{diag}(1,1,1,-N,N)$. Every zero returned has $N\mid S$ and $N\mid W$, and reduces to a zero of $\langle1,1,1,-N,N\rangle$: no CRT information.
* **The aligned normalization.** [H] $U=\operatorname{span}(e_X,e_T,e_Y,(0,0,0,1,1))$ is a rank-four summand on which the bilinear form of $\Psi$ vanishes mod $N$. Its preimage $L_1=\{S\equiv W\pmod N\}$ has index $N$, and $\Psi/N$ on $L_1$ in the basis $(e_X,e_T,e_Y,b_1,Ne_S)$, $b_1=(0,0,0,1,1)$, is
 $$\operatorname{diag}(1,1,1)\ \bot\ \begin{pmatrix}0&-1\\-1&-N\end{pmatrix},$$
 of determinant $-1$ and signature $(4,1)$. In coordinates $(X,T,Y,c,s)$ one has $S=c+Ns$, $W=c$ and the form $X^2+T^2+Y^2-s(2c+Ns)$. All zeros in $L_1$ have $N\mid S-W$; they are the factor pairs $(Ns,\,2c+Ns)$ of $NQ_3$.

The aligned lattice is unimodular, so a zero is found by reducing $I_{4,1}$ alone: no border, no gluing, no prime in a progression. The five-variable feasibility is therefore not the obstruction here. The two other normalizations, $L_1^-=\{S\equiv-W\pmod N\}$ and the degenerate one, are equally trivial, and the two mixed lattices ($S\equiv W$ modulo one hidden prime, $S\equiv -W$ modulo the other) are exactly the nontrivial square roots of $1$ mod $N$.

This is the cleanest falsification target for any proposed crossing: **an integral zero of $N(X^2+T^2+Y^2)=S^2-W^2$ with $S\not\equiv\pm W\pmod N$ is a factor of $N$, deterministically, and the feasibility algorithm cannot produce one.**

## 4. Jacobi-anisotropic family

**Lemma [H].** Let $N=pq$ with $p\equiv3$, $q\equiv1\pmod4$ and $\Phi=\operatorname{diag}(1,1,N,N,-N)$, of signature $(4,1)$. Every integral zero of $\Phi$ has $X\equiv T\equiv0\pmod p$. A primitive zero with $q\nmid X$ or $q\nmid T$ has a proper factor $\gcd(X,N)$ or $\gcd(T,N)$.

*Proof.* Mod $p$ the equation is $X^2+T^2\equiv0$, and $-1$ is a nonresidue mod $p$. $\square$

The useful zeros exist (the form is indefinite in five variables, hence isotropic over $\mathbb Q$). They are unreachable twice over. [H] The Smith factors are $(1,1,N,N,N)$, the radical mod $N$ is $\operatorname{span}(e_Y,e_U,e_W)$, and the preimage is $\{X\equiv T\equiv0\pmod N\}$: the claim's normalization forces the degenerate case at both primes. The alternative normalization needs an isotropic vector of $\langle1,1\rangle$ mod $N$; at $p$ there is none, so every nontrivial such vector already has $\gcd(X,N)=p$. Here the normalization step *is* the factorization. [INFERENCE] The same holds for general odd $N$ with $\Phi=\langle D_0,1\rangle\bot N\langle a,b,c\rangle$ and $\left(\frac{-D_0}{N}\right)=-1$.

## 5. Kill table for the suggested routes

| Route | What it reduces to | Status |
|---|---|---|
| Toggle the bad local chart with integral neighbors | Alignment and degeneracy are properties of the lattice mod $N$. An isometry of $\Psi\otimes\mathbb Q$ integral with unit determinant mod $N$ permutes $\{S\equiv W\}$ and $\{S\equiv-W\}$. A mixed lattice needs an isometry whose denominators contain exactly one hidden prime, e.g. a rational $y$ with $\Psi(y)$ divisible by $p$ only. | [H] for the reflection computation; [INFERENCE] in general |
| Structured products | The aligned set is closed under products: for $S_3=S_1S_2-W_1W_2$, $W_3=S_1W_2-W_1S_2$ one has $S_3-W_3=(S_1+W_1)(S_2-W_2)$ and $S_3+W_3=(S_1-W_1)(S_2+W_2)$. | [H] |
| Several independently masked equations | Single forms: §2. Two forms $\Phi_1=X^2-MZ^2+cU^2+NG_1$, $\Phi_2=X^2-MZ^2+c'U^2+AS^2+NG_2$ with $A/(c-c')=D_0$ a Jacobi nonresidue: every integral point has $U\equiv S\equiv0$ mod the nonresidue prime, and the useful locus is the complement of a clopen set in $X(\mathbb Z_N)$. But any point over a base point $[U_0:S_0]\in\mathbb P^1(\mathbb Q)$ either has $N$ in its common denominator, or needs $U_0^2\equiv D_0S_0^2\pmod q$. | [H] |
| Slice heights | §3: outside $Q_3=0$ any zero of height below $(N+1)/2$ splits $N$. Such zeros exist for every odd composite. Finding one is not covered by five-variable feasibility. | [H] |
| Self-reduction to smaller inputs | The class-group route through $K'=\mathbb Q(\sqrt M)$ (discriminant factored; $\mathfrak N=(N,\sqrt M-v)$; a narrow square root of $[\mathfrak N]$ gives a point of $T$) is ideal-class square-root extraction, i.e. index calculus. With $M\sim N^8$ that is slower than sieving on $N$. | [INFERENCE]; genus computation by hand only |

Dimension counting agrees. A generic isotropic $j$-plane in $n$ variables with $n-2j\ge3$ meets a fixed hard four-space in dimension at most $j+4-n\le1$ when $j=(n-3)/2$ and $n\ge7$, with equality only at $n=7$ and no guarantee; the planes that meet it lie in a proper closed subvariety. (My first attempt at a contradiction here was wrong: the projection of a totally isotropic subspace need not be totally isotropic.)

## 6. Side checks run

* **Line-lattice LLL trick fails for ternary forms [C].** For $T=\langle1,kN,-M\rangle$ with $N=10403$, six instances ($k\in\{1,2\}$, three prime multipliers each): the LLL-reduced shortest vector of the preimage of an isotropic line mod $p$ had $|T(x)|$ between $10^{27}$ and $10^{38}$ against $p$ between $10^{19}$ and $10^{23}$. Reason [H]: the preimage of a line has index $p^{n-1}$, so the majorant is about $p^{4/3}|d|^{2/3}$ in three variables, always above $p$. Scripts: `/tmp/qfs/test7.py` (not kept).
* **The claim's glue is consistent [C].** A probe on the lattice of `checks/unimodular_completion_glue.py` with $d=2P$, $P=17595247$: $\operatorname{rank}(C\bmod P)=5$, $\operatorname{rank}(R\bmod P)=1$, the over-lattice is integral of determinant $1$ and index $|d|$. A rank objection I had to non-squarefree determinants was wrong, since $A^tBA$ can lose rank over a finite field.

## 7. What a crossing would have to do

Any crossing must produce one of:

1. a nontrivial solution of $x^2\equiv Dy^2\pmod N$ (a second root independent of $v$, a nontrivial square root of $1$, or a solution of an anisotropic binary congruence); or
2. an arithmetic asymmetry between $p$ and $q$ that is not a quadratic character.

Within quadratic forms over $\mathbb Q$, the only $N$-visible asymmetry is the Jacobi symbol, and it produces anisotropy, which forces either total anisotropy or the degenerate case. [INFERENCE] Everything else (orders, smoothness, higher-degree residue symbols) is outside the quadric toolkit.

**First probe for a later session.** Run `checks/squarefree_quadric_completion.py` on $F$ (§2), $\Psi$ (§3) and $\Phi$ (§4) for a few semiprimes and confirm on every output that $N$ divides the forced coordinates. This machine-checks the three hand proofs in a few seconds and was not run here. A second cheap probe is to enumerate zeros of $\Psi$ with $Q_3\le B$ for a small $N$ and compare the counts of mixed and aligned zeros, confirming that no height-based sampler can avoid the trivial half.
