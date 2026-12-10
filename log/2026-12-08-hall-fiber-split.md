# Two planes in the Hall fiber, and which bridges can cross

A fully public rank-four Hamiltonian gives a different reduction. A computational-basis sample from its evolution to a random time $O(N^{1/4})$ factors with constant probability, without conditioning. The matrix has an efficient normalized quantum block encoding. On balanced inputs the required evolution time is sharp up to constants; a polynomial-in-*bit-length* classical sampler would have to fast-forward or use another method.

I did not find a classical polynomial-time splitter for arbitrary distinct primes $p,q$. There is a bottleneck even if **every single-intermediate subgroup bridge except the requested one is supplied for free**. Starting from subgroups of matching local classes, $T$ adaptive bridge draws produce a mismatch with probability at most $T(1/p+1/q)$. For coherent neighbor preparation and reflections the bound is $4T^2(1/p+1/q)$. Both statements allow starting on the positive-dimensional intersection of the two components. A uniform *whole flag* is a different operation: it already factors in the smaller group $C_{N^2}\times C_N$.

## The subgroup and its two coordinate planes

Put $R=\mathbb Z/N$, $G=C_{N^2}\oplus C_N^2$, $D=NG$, and $S=G[N]$. Locally at $r\mid N$, $D_r$ is a distinguished line in the three-space $S_r$. For a subgroup $H_r$ of order $r^2$ there are three possibilities:

| Class | Description | Number |
| --- | --- | ---: |
| $C$ | cyclic; contains $D_r$, is not contained in $S_r$ | $r^2$ |
| $E$ | a plane in $S_r$ not containing $D_r$ | $r^2$ |
| $F$ | $D_r\subset H_r\subset S_r$ | $r+1$ |

A cyclic generator has a unit long coordinate, which can be normalized to 1; its two short coordinates are free. The elementary groups are all planes in $S_r$. Those containing $D_r$ correspond to lines in $S_r/D_r$. Write $h_r=2r^2+r+1$. The uniform law has independent local choices and its exact type-splitting probability is

$$\Pr[\text{cyclic at exactly one prime}]=\frac12-\frac{(p+1)(q+1)}{2h_p h_q}.$$

For generators $(a_i,b_i,c_i)$ of the actual subgroup, $\gcd(N,a_1,a_2,\ldots)$ is divisible by $r$ precisely when $H_r$ is elementary. No group-order algorithm is required. Conversely, given the factors, draw from the table with the stated weights and combine by CRT. For the ambient [index sampler](../claims/unfactored-index-hecke-sampler.md), let $\Lambda=\operatorname{diag}(N^2,N,N)\mathbb Z^3$. The desired lifts are the index-$N^2$ lattices containing $\Lambda$. At $r$ the number of all such-index candidates *before* containment is $(r^2+1)(r^2+r+1)$: an elementary quotient gives a line mod $r$, and a cyclic quotient gives a primitive linear functional mod $r^2$ up to a unit. Thus ambient rejection accepts with probability $\prod_{r=p,q} h_r/((r^2+1)(r^2+r+1))$, asymptotic to $4/N^2$ as both primes grow.

There is an integral point model

$$X=\{[u:v:x:y]\in\mathbb P^3:uv=0\}.$$

At $r$, the plane $v=0$ represents the groups containing $D_r$: take the inverse image of the line $[u:x:y]$ in $(G/D)_r$. The plane $u=0$ represents planes in $S_r$: take the kernel of the functional $[v:-y:x]$ in coordinates $D_r\oplus(S_r/D_r)$ from the given direct-product presentation. On $u=v=0$ both give the inverse image of the line $[x:y]$ in $(S/D)_r$. Thus $X(R)$ models the actual fiber by CRT, including pairs lying exclusively on *opposite* planes. This is a point identification, not an assertion that a mixed-characteristic cyclic group of order $r^2$ is an $\mathbb F_r$-vector space. The change of model does not require a hidden computational oracle: in either direction a nontrivial local-class difference exposes a gcd; after that one can work locally. On common classes the displayed plane coordinates are public. For instance the long coordinate in $S$ divided by $N$ identifies $D$ with $R$.

A global choice between the two planes misses *all* $(C,E)$ and $(E,C)$ pairs. Even with arbitrary distributions within the chosen plane the TV distance from the full law is at least $2p^2q^2/(h_p h_q)$, tending to $1/2$. This support bound is sharp for unrestricted laws on the union of the two global planes. It applies independent of degree to mixtures of maps from integral schemes over $\mathbb Z$ into $X$ defined on their input open sets: the image of each irreducible source lies in one closed plane. It does **not** forbid factoring by reaching $F$ at just one prime from the $v=0$ plane. For a uniform point of that plane this has probability at most $1/p+1/q$; highly nonuniform maps need separate treatment.

## All single-intermediate bridges

Use the order exponent $j$ as the level ($|H_r|=r^j$). At level 1 the classes are $D$ and the other lines $L$ of $S_r$; at level 3 they are $S$ and the other maximal subgroups $M$. Levels 0 and 4 are singletons. The following calculation is local; omit the subscripts $r$. Annihilators exchange levels $j,4-j$, $D,S$, and $C,E$, fixing the class $F$. One can use the coordinate perfect pairing with denominators $r^2,r,r$.

Given nested endpoints, draw one uniform intermediate at a prescribed strict level. The only exception in the table below is the draw at level 2 in $[0,G_r]$, which is the target itself. Here are all other cases up to annihilators; multiplicities count possible outputs.

| Endpoints; requested level | Output multiplicities |
| --- | --- |
| $[0,G_r]$; 1 | $r^2+r$ other lines, $1$ distinguished line |
| $[0,H]$, $H$ at level 2; 1 | $C$: only $D$; $E$: all $r+1$ other lines; $F$: $r$ other lines and $D$ |
| $[0,S]$; 1 or 2 | 1: as in $[0,G_r]$; 2: $r^2$ of class $E$, $r+1$ of class $F$ |
| $[0,M]$, $M\ne S$ maximal; 1 or 2 | 1: $r$ other lines and $D$; 2: $r$ of class $C$, one of class $F$ |
| $[D,S]$; 2 | all $r+1$ of class $F$ |
| $[D,M]$, $M\ne S$; 2 | $r$ of class $C$, one of class $F$ |
| $[L,S]$, $L\ne D$; 2 | $r$ of class $E$, one of class $F$ |
| $[L,M]$, $L\ne D$, $M\ne S$, $L\subset M$; 2 | only $M\cap S$, of class $F$ |

Indeed $M\ne S$ has type $(2,1)$ with socle $M\cap S$ of dimension two containing $D$. Its maximal subgroups besides the socle are cyclic, and $M/L$ is cyclic when $L\subset M$ and $L\ne D$. The other entries count lines or planes through a specified subspace. In every row the same class wins for every prime, with exceptional probability at most $1/r$; in particular $(r+1)/(r^2+r+1)<1/r$.

Call a stored subgroup synchronized if its two local classes agree. Start with any synchronized records, including any number of prescribed points of $F$ and the public $D,S$. A bridge on nested endpoints of orders $N^i,N^k$ returns a uniform subgroup between them of order $N^j$, $i<j<k$, excluding $(i,j,k)=(0,2,4)$. Conditional on a synchronized history, the table gives a common winning class. The probability of leaving synchronization is at most $\delta=1/p+1/q$, even for coupled local draws with the stated uniform marginals. Adaptively choosing the interval, copying labels, applying even correlated automorphisms of $G$, or restarting at the intersection does not change the union bound $T\delta$. This bounds the witnessed local-class mechanism, not arbitrary arithmetic on integer representatives.

The coherent version retains the endpoints. With prior record $e$, allow the isometry $A|e\rangle=|e\rangle\sum_H a_{eH}|H\rangle$ having the bridge measurement law (arbitrary phases), its adjoint as a contraction, and the star reflection $I-2AA^*$. Write $P,P'$ for the synchronized subspaces of the old and new records. Orthogonality of the retained labels gives $\|(I-P')AP\|\le\sqrt\delta$; also $(I-P)A^*P'=0$ because erasing the last label of a good record leaves a good record. Thus the reflection takes at most $2\sqrt\delta$ in norm from good records to bad ones. Global coherent controls, wire permutations and contractions preserving the good subspace may be interspersed. The triangle inequality over $T$ uses bounds the probability of measuring any nonsynchronized label by $4T^2\delta$. Conditioning on an event of probability $\alpha$ costs at most $1/\alpha$ in either probability bound. This does not prescribe arbitrary dirty-ancilla extensions of $A$, or bound general quantum circuits. Signed classical sums of bridge laws have the analogous elementary restriction: on the mismatch event the numerator is bounded by the sum of the absolute coefficients times the largest path bound, before normalization.

## What integral Hall convolution adds

A uniform saturated flag is not a sequence of the uniform conditional draws just listed. At its middle vertex $H$, its multiplicity is the number of composition series of $H$ times that of $G_r/H$. This gives $r+1$ per $C$ or $E$ and $(r+1)^2$ per $F$: the quotient of a $C$ is elementary, that of an $E$ is cyclic, and that of an $F$ is elementary. In total there are $(r+1)(3r^2+2r+1)$ flags. The codimension-one family $F$ now has asymptotic mass $1/3$, not $O(1/r)$. Integral multiplicities do change the target law; the proper-bridge bound concerns how one generates it.

In fact a rank-two example isolates the missing operation. Take $M_0=C_{N^2}\oplus C_N$, a public index-$N$ subgroup of $G$, maximal at each hidden prime. At $r$ a saturated flag consists of a line $L$ and a maximal subgroup $K$. Among the $r+1$ choices for each, $L\subset K$ exactly when $L=rM_{0,r}$ or $K=M_{0,r}[r]$. Thus the flag curve is two projective lines meeting at a point and has $2r+1$ points. A uniform flag in $M_0$ identifies the distinguished line locally with probability $(r+1)/(2r+1)$; the two events are independent. A line written $\langle(Na,b)\rangle$ detects the distinguished primes by $\gcd(b,N)$. Drawing $L,K$ independently and imposing incidence has acceptance $\prod_r(2r+1)/(r+1)^2\sim4/N$. This is why a bridge oracle that returns *multiple* jointly uniform intermediate labels in even a proper subinterval was excluded above.

There is also a spectral test with no subgroup-sampling assumption. The unsigned local line/maximal incidence matrix $B_r$ has ones only in its distinguished row and column. It has rank two; the composite matrix $B=B_p\otimes B_q$ has rank four. Its exact squared Frobenius norm is

$$\operatorname{tr}(BB^*)=(2p+1)(2q+1)=4N+2(p+q)+1.$$

So an exact succinct trace algorithm for this rank-four convolution factors directly by a quadratic equation. Low rank alone does not give the trace. Identify row and column labels by matching the distinguished labels and matching the other labels in any fixed bijection. On the orthonormal basis of the distinguished label and the uniform vector of the other $r$ labels,

$$B_r/\sqrt r=\begin{pmatrix}r^{-1/2}&1\\1&0\end{pmatrix}=J_r+r^{-1/2}P_0,$$

where $J_r$ swaps the two vectors and kills their orthogonal complement; $B_r$ also kills that complement. Hence $B/\sqrt N$ is within $\beta=p^{-1/2}+q^{-1/2}+N^{-1/2}$ in operator norm of $J_p\otimes J_q$. The latter preserves the span of synchronized basis labels: it swaps the distinguished pair and the two-field uniform generic pair, killing generic sum-zero directions. Even ideal Hamiltonian evolution for time $t$ under the normalized unsigned convolution leaks at most $|t|\beta$ in norm from that span, by the Duhamel identity. This gives a precision/time restriction on using the small-rank operator coherently, not a lower bound for exact symbolic tracing or fast-forwarding it.

## A public rank-four evolution whose long-time output splits

Use the affine charts of the last flag curve with distinguished labels 0. No projective label set or unknown dimension is needed. On the known register $x\in R$ take the real symmetric Hamiltonian

$$A_{xy}=N^{-1/2}\mathbf1_{\,N\mid xy}.$$

Prepare $|0\rangle$, choose a uniform integer $0\le t<M=\lceil16N^{1/4}\rceil$, evolve by $\exp(-itA)$ and measure $x$. After trial division through $2^{16}$, the probability that $\gcd(x,N)$ is proper is at least $1/8$. Thus even a classical sampler within $1/16$ TV of the joint $(t,x)$ law gives a factor with constant probability. The time here is the *numerical* evolution time, not its encoding length.

For the proof, at $r$ use the two states $|0\rangle$ and the uniform vector of the nonzero labels. In this subspace the local matrix is

$$H_r=\begin{pmatrix}a_r&b_r\\b_r&0\end{pmatrix}
=\tfrac12a_r I+s_r Z_r,\quad
a_r=r^{-1/2},\quad b_r=\sqrt{1-1/r},\quad s_r=\sqrt{1-3/(4r)}.$$

Here $Z_r=(b_r X+(a_r/2)Z)/s_r$ is an involution and $X,Z$ are the usual Pauli matrices. CRT gives $A=H_p\otimes H_q$ on the four-dimensional invariant subspace of the input. Put $\gamma=a_r/(2s_r)$; then $\|Z_r-X\|^2=2(1-\sqrt{1-\gamma^2})\le2\gamma^2\le a_r^2$. The product expansion of $H_p\otimes H_q$ has four commuting terms: a scalar, $s_pa_q Z_p\otimes I/2$, $a_p s_q I\otimes Z_q/2$, and $s_ps_q Z_p\otimes Z_q$. In the exponentials replace the involutions by $X$, or $X\otimes X$. The total norm error is at most $2(a_p+a_q)$ **uniformly in $t$**, since $e^{-i\theta Z_r}=\cos\theta\, I-i\sin\theta\,Z_r$. The two-qubit flip preserves the subspace with exactly one zero label. The two single flips on the initial state therefore give

$$\Pr[\text{proper gcd}\mid t]=\tfrac12(1-\cos(t s_pa_q)\cos(t a_p s_q))+O(a_p+a_q).$$

The error in this probability is at most $4(a_p+a_q)$. For $\theta=s_pa_q+a_p s_q$ one has $N^{-1/4}\le\theta<\pi$, by AM–GM and $s_r>1/2$. The mean of $\cos(t\theta)$ over the chosen times is at most $\pi/(M\theta)$ in absolute value by the geometric sum. The cosine at the *difference* frequency is at most 1, even for nearly equal primes. The product-to-sum identity now gives mean splitting probability at least $1/4-\pi/64-4(a_p+a_q)>1/8$ after the stated trial division. Conversely $H_r=X+O(a_r)$ on this subspace, so Duhamel bounds splitting by $O(t^2(a_p+a_q)^2)$ at short times. On balanced pairs the threshold for constant success is of order $N^{1/4}$. This is an evolution-time statement, not a query lower bound for algorithms exploiting the integer structure of $A$.

The normalized matrix also admits a constant-scale quantum block encoding (a unitary having $A$ divided by an absolute constant as its success block), to precision $\eta$ in $\operatorname{poly}(\log N,\log(1/\eta))$ gates. Write $|+\rangle$ for the uniform residue state. Its two full axes contribute $|0\rangle\langle+|+|+\rangle\langle0|-N^{-1/2}|0\rangle\langle0|$, three publicly preparable rank-one blocks. The rest exchanges the uniform vectors on the *nonzero* multiples of $p$ and of $q$, with coefficient $c=\sqrt{(p-1)(q-1)/N}$; it kills orthogonal differences. Implement this block on an input $x$ by coherently computing $d=\gcd(x,N)$ and allowing success only for $1<d<N$. In that sector $e=N/d$ is known in a register, and $x=dk$, $1\le k<e$. Invert uniform-state preparation on $[1,e-1]$, requiring its zero output in the success block. Exchange $d,e$, prepare a uniform $\ell$ on $[1,d-1]$ for the old $d$, and output $e\ell$. An ancilla rotation supplies $c$, computed from $d,e$ on this sector. The new divisor label can be uncomputed from the output gcd. Interval uniform states use successive rotations with probabilities given by the two child interval lengths. Combining the four blocks by an equal superposition of controls gives constant scale. This supplies matrix access, not fast-forwarding: a simulation linear in $t$ is still exponential in the input length.

Two access distinctions matter. Conditional on $x$, a random neighbor $y$ is easy: sample a multiple of $N/\gcd(x,N)$. Sampling the *row* with probability proportional to its squared norm is stronger: its mass is proportional to $\gcd(x,N)$, and at $r$ its zero-label probability is $r/(2r-1)$, independently at the two primes. This row primitive already splits. Also, for the unnormalized affine matrix $K=\sqrt N A$, $(K^2)_{xz}=\gcd(N,x,z)$, but $(K^3)_{00}=(2p-1)(2q-1)=4N-2(p+q)+1$. Exact cubing in a succinct representation with entry access would therefore factor. Given the factors, the *long-time* law above does have a classical fast-forward sampler: exponentiate the displayed four-dimensional matrix to the desired precision using the commuting involutions, measure its two class bits, draw uniform nonzero residues for the generic bits and use CRT. The precision cost is polynomial in $\log N,\log(2+t),\log(1/\eta)$ for TV error $\eta$.

## Nilpotents and correlated unit lifts

The equal-characteristic invariant-plane scheme makes the singularity explicit. Take $T e_4=e_1$, zero on $e_1,e_2,e_3$. A $T$-stable plane over a field is contained in $\ker T$ or contains $\operatorname{im} T$. In Plücker coordinates these two planes have $p_{24}=p_{34}=0$, leaving $p_{14}p_{23}=0$ as the Grassmannian relation. This gives the reduced model above. Near the crossing plane $\langle e_1,e_2\rangle$ use graph vectors $e_1+a e_3+b e_4$, $e_2+c e_3+d e_4$. Stability imposes

$$ab=b^2=ad=bd=0.$$

Indeed the images are $b e_1,d e_1$. The reduced chart is $b=0,ad=0$ with $c$ free. The embedded nilpotent $b$ adds no point over squarefree $R$. At a point of the crossing one can lift to modulus $N^2$ with $a=NA,d=ND$ for *arbitrary* first normal coefficients $A,D$. To lift that choice to $N^3$ already requires $AD=0\bmod N$, independent of all new digits. Uniform first coefficients satisfy this with probability $(2p-1)(2q-1)/N^2\sim4/N$. In the unreduced scheme $b=NB'$ must also satisfy $B'=0\bmod N$ to lift. More precision delays the product obstruction if one prescribes more leading zeros; it does not turn arbitrary first directions into branches.

For any element $z\bmod N^k$, unequal truncated local valuations are detectable without knowing either prime: remove the largest common power $N^j$ dividing its integer representative, up to $j=k$. If $j<k$, then $\gcd(N,z/N^j)$ is a proper factor exactly when the two valuations differ. Multiplying a lift by correlated units preserves those valuations. For example, the difference of $u(1+Na)$ and $u(1+Nb)$ for unit $u$ tests $a-b$ after removing $N$; it supplies no fresh independent local choice.

A degree bound also covers correlated lifts formed from common random parameters. In a public menu, clear the unit denominators of the normal-coordinate readings, charging poles separately. Suppose their numerators and denominators $f_j$ have total degree sum $D_0$ *after substitution of the common parameters*, which are independent uniform residues or units. If any polynomial is identically zero at one prime but not the other, evaluating it on fresh parameters gives a proper gcd with probability at least $1-\deg(f_j)/(\min(p,q)-1)$; the coefficients may depend on $N$, and expanding monomials is unnecessary. Otherwise every reading is formally zero at both primes or nonzero at both. A proper gcd then needs a zero of a nonzero polynomial at one prime, so Schwartz–Zippel and a union bound give at most $D_0((p-1)^{-1}+(q-1)^{-1})$ for the whole menu. The same bound divided by $\alpha$ holds after any common acceptance test of probability $\alpha$. No independence among the readings is assumed. Adaptive menus on fresh parameters can use this estimate conditionally; choosing a new polynomial after seeing its own parameters is not covered without charging the composed degree. For charts where $uv=0$ is promised on an inverse-polynomial fraction and $u,v$ are generically nonzero at a given large prime, the promise itself contradicts the zero bound for the product unless one pays for the conditioning.

The bounds tend to zero on balanced growing inputs for **each fixed polynomial** in $\log N$ for the step count, composed degrees, and inverse acceptance. They are not extrapolations from a finite search. Small primes can be trial-divided. Unbounded formal degree matters: from the $v=0$ plane take the line coordinates $[u:1:0]$ with $u=z^m-1$ for a uniform unit $z$. If $p-1\mid m$ and $q-1\nmid m$, the $p$-point lies in $F$ and the $q$-point in $C$ with probability at least $1/2$. This really splits the input without rare conditioning, but is the usual order-exponent gcd test (for example a Pollard $p-1$ exponent), not a general Hall construction. The [composite Hecke sampler](2026-12-08-composite-hecke-construction.md) supplies a genuine random neighbor; it supplies neither the unsigned trace nor a synchronized-to-independent component operation. Factoring first by Shor and sampling by CRT is of course possible quantumly. No classical simulator of that operation follows from the bridge oracles.