# Small generators on a cyclic norm shell

Write $N=sr$, where the prime $s$ splits completely in $K$ and $r$ is inert. Either prime may be the larger one. For the supplied $K_7$ example at $143$, **$s=13$ and $r=11$**. The reduced denominator is $13$; the gcd of the numerator coefficients with $143$ is $11$.

There is an **unconditional randomized polynomial-time reduction from factoring any semiprime to finding any rational point on a smooth, rationally soluble cubic in eight variables, and separately in nine variables**. Complementary cyclic fields force a factor in every primitive point. Random Shanks fields with disjoint ramification supply the complementary pair with constant probability, using the cyclic Hasse norm theorem to establish solubility. This is a reduction to point search, not an algorithm for that search. For the original tiny-conductor shell a separate rank-$(d-1)$ grid gives $m=O_d(\sqrt\ell(1+\log\ell))$ and a two-way reduction on mixed fields; GRH is needed only for coverage by that particular tiny-conductor menu.

## A short collision in $d-1$ directions

Let $K$ be the degree-$d$ subfield of $\mathbb Q(\zeta_\ell)$, $d\mid\ell-1$, $d$ an odd prime, $\ell\nmid N$. Let $H$ have index $d$ in $(\mathbb Z/\ell)^\times$. The orbit sums $\eta_i=\sum_{a\in g^iH}\zeta_\ell^a$ are an integral basis: the nonzero powers of $\zeta_\ell$ are an integral basis upstairs, permuted by $H$, and taking the fixed lattice sums each orbit. Here $-1\in H$ so $K$ is totally real. With $f=(\ell-1)/d$ one has

$$\operatorname{Tr}(\eta_i)=-1,\qquad \operatorname{Tr}(\eta_i\eta_j)=\ell\,\mathbf1_{i=j}-f.$$

Indeed there are $f$ pairs $a+b=0$ for $i=j$, none for $i\ne j$. Each zero contributes $\ell-1$ to the upstairs trace and each nonzero sum contributes $-1$; divide by $f$. In particular $\Delta_K=\ell^{d-1}$. Only $\ell$ ramifies and it is totally ramified, by restriction from the prime cyclotomic field.

Suppose first that $s$ is known. Write $(s)=P_1\cdots P_d$ and for $e\in\{0,\ldots,L\}^{d-1}$ use the distinct fractional ideals

$$I_e=\prod_{i<d}(P_i/P_d)^{e_i},\qquad \operatorname{Nm}I_e=1.$$

Their real embedding lattices all have covolume $\sqrt{\Delta_K}$. Choose a shortest nonzero vector $a_e$ for $\operatorname{Tr}(a^2)$. Let $V_d$ be the Euclidean unit ball volume and $c_d=2\max(1,(2/V_d)^{1/d})$. Minkowski's convex body theorem gives $|\tau a_e|\le b=c_d\Delta_K^{1/(2d)}$. For $d=3,5,7$ take $c_d=2$. Then $J_e=(a_e)I_e^{-1}$ is an integral ideal of norm $|\operatorname{Nm}a_e|\in[1,B_d]$, where $B_d=b^d$. There are at most $B_d(1+\log B_d)^{d-1}$ such ideals. Locally the number of ideals of norm $v^k$, $v$ prime, is bounded by the coefficient of $T^k$ in $(1-T)^{-d}$ (use the Euler factors $(1-T^{f_P})^{-1}$). Summing the resulting ordered $d$-fold divisor function up to $B_d$ gives the bound by $d-1$ harmonic sums.

Take $L=\lceil B_d^{1/(d-1)}(1+\log B_d)\rceil$. Two $J_e$ coincide. Their generator quotient $u=\pm a_e/a_{e'}$ has norm $1$ (odd $d$ permits the sign change), and $(u)=I_e/I_{e'}$. Both orientations have all embeddings bounded by $B_d$: every $|\tau a|\ge b^{1-d}$ because $|\operatorname{Nm}a|\ge1$. Orient so $v_{P_d}(u)\ge0$. Then $v_{P_i}(u)\ge-L$ at every other prime; the valuation vector is nonzero and sums to zero. Set $m=-\min_i v_{P_i}(u)$. Thus

$$1\le m\le L=O_d(\sqrt\ell(1+\log\ell)),\quad \alpha=N^mu\in\mathcal O_K\setminus N^m\mathcal O_K,\quad \operatorname{Nm}\alpha=N^{dm},\quad \max_\tau |\tau\alpha|\le B_dN^m.$$

Here $B_3=8\ell$, $B_5=32\ell^2$, $B_7=128\ell^3$. This improves the exponent, not just the bit length of its description. The extra directions cost polynomially many grid entries for fixed $d$ and $\ell\le C\log^2 N$. Period multiplication and a cyclic generator can be computed by orbit arithmetic modulo $\ell$. Over the **known** $\mathbb F_s$ one can decompose the split étale algebra by randomized polynomial-time finite-field arithmetic; small $s\le d$ can be enumerated. HNF arithmetic gives $I_e,J_e$ and tests equality. Exact shortest-vector search for the rational positive definite trace form costs polynomial bit time in fixed dimension, e.g. by LLL and fixed-dimensional shortest-vector enumeration. Ideal powers here have $O_d(L\log N+\operatorname{poly}(\log\ell))$-bit HNF entries/denominators: clear the common denominator $s^{(d-1)L}$, and use the resulting integral ideal's index. No regulator enters these computations.

Conversely, $u=\alpha/N^m$ from **any** off-sublattice solution has reduced denominator $D>1$. At the inert prime $r$, $v_r(\operatorname{Nm}u)=d\,v_{(r)}(u)=0$. Hence $D$ is a pure power of $s$, and $\gcd(D,N)=s$. With integral-basis coefficients $a_i$ of $\alpha$ compute $D=N^m/\gcd(N^m,a_1,\ldots,a_d)$. Testing just the raw numerator against $N$ need not work for $m>1$. This direction has no height hypothesis. Neither direction on a *given mixed field* uses GRH. The proposed public menu for arbitrary semiprimes uses GRH only to guarantee a good conductor within its cutoff: effective Chebotarev in $\mathbb Q(\zeta_d,s^{1/d},r^{1/d})$ selects a prime fixing $\zeta_d$ and one radical but not the other. The fixed-degree Kummer classes of distinct rational primes are independent (valuations remain prime to $d$ over $\mathbb Q(\zeta_d)$), and the logarithmic discriminant is $O_d(\log N)$. Searches on a menu may verify gcds and impose the promised solver's time bound on nongood fields. No test for deciding which field is good is implicit.

## Which integral points are being counted?

The shell forces $\alpha=r^m\beta$ and $\operatorname{Nm}\beta=s^{dm}$. Thus the archimedean test is $|\tau\beta|\le B s^m$; $r$ drops out entirely. The possible ideals $(\beta)=\prod P_i^{k_i}$ have $k_i\ge0$, $\sum k_i=dm$ and must be principal. The central allocation $k_i=m$ gives the sublattice, the others its complement. Generators of positive prescribed norm form one orbit under units of norm $+1$, since $d$ is odd. For $m=1$, the only cubic off-center allocations are permutations of $(3,0,0),(2,1,0)$. They require respectively $[P_i]^3=1$ or $[P_i]=[P_j]$ for distinct $i,j$ (divide the second allocation by $(s)$).

Uniformly in $K$, the number of off-sublattice *points*, not ideal orbits, is at most

$$\left({dm+d-1\choose d-1}-1\right) O_d((1+\log B)^{d-1}).$$

For a nonidentity norm-one unit $w$, $\operatorname{Tr}(w^2)\ge d+1$: the integer trace is at least $d$ by AM–GM and equality forces $w=\pm1$, with $-1$ of norm $-1$. Distinct points in one log-unit translate therefore have sup separation at least $\tfrac12\log(1+1/d)$ in their $d$ log absolute values, or $1/(d-1)$ times that after omitting the last one. The logs of $\beta/s^m$ sum to zero and lie in $[-(d-1)\log B,\log B]$. Packing in $d-1$ dimensions proves the estimate. In particular the shell contains only polynomially many points in the input bit length for the bounds above. This does not give a polynomial-time way of listing them without $s$.

There is a concrete ambient density bound. Since $|\tau\eta_i|\le f$, every integral-basis coefficient cube of radius $\lfloor BN^m/(\ell-1)\rfloor$ centered at zero lies in the embedding box. For $B\ge\ell-1$ the ambient box therefore contains at least $(2N^m+1)^d$ integral points. The fraction on the off-sublattice shell is at most $N^{-dm}\operatorname{poly}_d(\log N)$ in the stated range. Even on the forced sublattice $r^m\mathcal O_K$ the corresponding upper bound is $s^{-dm}\operatorname{poly}_d(\log N)$.

## Hilbert 90 gives the preimage, not its support

Write $\sigma$ for a generator of $\operatorname{Gal}(K/\mathbb Q)$. Every rational norm-one element is $u=\sigma(v)/v$. Its preimages are a single $\mathbb Q^\times$-line. Equivalently, solve the rational linear system $\sigma(v)=uv$ and select *primitive integral* $v$ (coefficient gcd $1$), unique up to sign. Without this normalization, the condition “$r\nmid\operatorname{Nm}v$” is false: replace $v$ by $rv$.

Number the $P_i$ cyclically and write $e_i=v_{P_i}(v)$. At any prime ideal $T$, $v_T(u)=v_{\sigma^{-1}T}(v)-v_T(v)$. Thus

* $v\mid N^m\sigma(v)$ iff the valuations of $(v)$ are invariant at primes away from $N$ and $e_i-e_{i-1}\le m$ for all $i$. Away from $N$ the divisibility inequalities telescope round each orbit, so they really are equalities.
* At an unramified rational prime away from $s$, such invariance plus primitivity excludes all prime factors there. In particular no primitive $v$ has $r\mid\operatorname{Nm}v$, *whether or not* it yields an $S$-integer. The unique prime $R_\ell$ above $\ell$ may occur to exponent $0\le a<d$.
* Consequently the exact primitive preimages of the off-sublattice divisibility problem have $(v)=R_\ell^a\prod_iP_i^{e_i}$, $\min e_i=0<\max e_i$, and the preceding cyclic difference bound. This gives $|\operatorname{Nm}v|=\ell^a s^t$, $1\le t=\sum e_i\le md(d-1)/2$ by walking from a zero around the cycle. Conversely any such principal ideal and primitive generator gives the divisibility and nonintegrality; the archimedean inequalities still need checking. If $|\tau u|\le B$, the largest $|\tau v|$ is at most $|\operatorname{Nm}v|^{1/d}B^{(d-1)/2}$ by multiplying the ratios around the cycle.

Even without $S$-integrality, for primitive $v$ one has

$$s\mid\operatorname{den}(\sigma v/v)\quad\Longleftrightarrow\quad s\mid\operatorname{Nm}v\quad\Longleftrightarrow\quad\gcd(N,\operatorname{Nm}v)=s.$$

At $s$, not all $e_i$ can be positive, so a positive one gives a nonconstant orbit and a negative valuation in the quotient. Thus ignoring the unwanted denominator primes is allowed, but success means the determinant of multiplication by $v$ already has a proper gcd. A uniformly random nonzero residue vector at $s$ passes with probability exactly $1-(s-1)^d/(s^d-1)$. A primitive $v$ need not itself display $s$ as an integer coefficient gcd.

There is an ideal version: for *any* fractional ideal $I$ the computable integer $[I+\sigma I:I]$ is prime to $r$ and divisible by $s$ exactly when the $P_i$-valuations of $I$ are not constant. Use componentwise minima for the sum and take norms. Multiplication, inversion, ideal sum/intersection and conjugation cannot manufacture this asymmetry from ideals whose valuations were constant at $s$. On passing to $S$-units, the ordinary norm-one units are the kernel of the valuation map, and its image consists precisely of sum-zero integer vectors $k$ with $\prod P_i^{k_i}$ principal (choose the sign of a generator for norm $+1$). Computing the extra $S$-unit directions, or a Gröbner/linear algebra procedure returning such an $I$ or $v$, would therefore factor $N$. The collision algorithm above proves the converse on these inputs. This is an equivalence, not a lower bound on integer factoring.

The modular norm polynomial gives another explicit test for an elimination method. At both primes its geometric zero divisor is an arrangement of $d$ independent hyperplanes, so dimension and geometric component degrees are identical. Over $\mathbb F_r$ the polynomial is irreducible: Frobenius cycles the $d$ distinct linear factors transitively. Over $\mathbb F_s$ all the factors are rational. In a factorization over $(\mathbb Z/N)[\mathbf X]$, one factor must reduce to a nonzero constant at $r$. Unless that factor is already a global unit constant, some positive-degree coefficient is nonzero at $s$ and zero at $r$; take its gcd. Thus an ordinary monic factor of intermediate degree at both places is not available. Returning a degree-jumping factor, just like returning a noncentral ideal, is already enough to split $N$.

## The tangent section and its denominators

Normalize the projective equation to $\operatorname{Nm}(X)=w^3$ by dividing the original $X$ by $N^m$. Over a splitting field it is $X_1X_2X_3=w^3$. It is **not** a smooth cubic surface: it has three singular coordinate vertices at $w=0$. The only geometric lines are the three boundary lines. Indeed on any other line the product of three linear forms would be the cube of the nonzero linear form $w$, forcing all three restrictions proportional to $w$ and the map constant. The boundary lines are permuted by Galois; there is no rational point at infinity because $K$ is a field. The 27-lines construction for smooth cubic surfaces does not apply.

At $(1:1)$ the tangent plane is $\operatorname{Tr}X=3w$, or $\operatorname{Tr}X=3N^m w$ in the original coordinates. Along $1+t h$ with $\operatorname{Tr}h=0$,

$$\operatorname{Nm}(1+t h)=1+t^2 S_2(h)+t^3\operatorname{Nm}h,\qquad S_2(h)=-\tfrac12\operatorname{Tr}(h^2)<0\quad(h\ne0).$$

The third intersection is $u=1-S_2(h)h/\operatorname{Nm}h= h^3/\operatorname{Nm}h$, by the characteristic equation of $h$. Every primitive trace-zero direction up to sign gives one distinct nonidentity point on the tangent section, and conversely $u-1$ gives its direction. Thus the tangent algorithm succeeds at finding *rational* points. To reach an $S$-integral shell point, its input must solve the binary norm equation $|\operatorname{Nm}h|=\ell^a s^t$, $0\le a<3$, $1\le t\le m$. Indeed at an unramified split prime a primitive $h$ has a zero valuation, and $3v_P(h)-v_s(\operatorname{Nm}h)$ cannot all vanish unless all valuations are equal. At the inert primes primitivity rules out divisibility, and the ramified prime cancels in $h^3/\operatorname{Nm}h$. At $s$ trace zero forbids reductions with exactly two zero components, so a divisible direction has valuations $(t,0,0)$ up to permutation. Its reduced denominator at $s$ is exactly $s^t$. On the trace-zero projective line over $\mathbb F_s$, exactly three directions have zero norm: set one of the three components to zero. Thus uniform directions expose a factor with probability $3/(s+1)$ even if *all other denominator primes are allowed*. The trace map is surjective integrally by the period basis, so reduction of the trace-zero lattice gives the claimed plane.

There is a density obstruction for the *entire* tangent pencil at $m=1$, not just a bound for blind sampling. Put $s,r\in[X,2X]$, allow every $\ell\le (\log X)^C$ and $B\le(\log X)^C$ with fixed $C$. A primitive successful $h$ has $|\tau h|^3\le B|\operatorname{Nm}h|\le 2B\ell^2 X$. In the trace-zero real plane, distinct integral points have Euclidean separation at least $\sqrt3$ by AM–GM applied to the norm of their difference. For each $\ell$ there are $O(1+(B\ell^2 X)^{2/3})$ possible $h$. Each norm $\ell^a s$ determines $s$. Including either orientation, the fraction of balanced semiprimes with **any** height-bounded off-sublattice tangent point at $m=1$ is therefore $\le X^{-1/3+o(1)}$. This argument does not extend to all $m$ by putting $m=1$ in a denominator of greater depth.

A secant from two rational norm-one points that are units at every prime over $N$ has a similar first-exit test. Divide by the first point and write the second as $1+t_0h$, with $h$ primitive integral and $t_0\ne0$. Then $t_0$ is integral at $s$ and $r$. The other root on the secant is $t_1=-S_2(h)/\operatorname{Nm}h-t_0$ by the quadratic factor of the line's cubic. If the new point has an $s$-denominator, then $s\mid\operatorname{Nm}h$ and a gcd on $h$ already splits $N$. Multiplying back by the first point does not change valuations there. No archimedean hypothesis or bounded number of previous integral secants is required for this test.

## Padding: an explicit rational section with an exact gcd

In a diagonal sum of field-norm blocks $\sum c_i\operatorname{Nm}(x_i)$ over $\mathbb Q_r$, each nonzero term has valuation $v_r(c_i)\bmod3$. If all residues are distinct there is a unique minimum, hence anisotropy. In particular the nine-variable form with coefficients $1,N,N^2$ has no nonzero rational solution. Conversely a repeated residue suffices for local isotropy: adjust valuations by powers of $r$ and cancel the two terms using surjectivity of the unramified norm on units (finite-field norm, then nonsingular Hensel lifting). For pure powers of $N$ with coefficients $\pm1$, the corresponding pair already cancels over $\mathbb Q$ by rational rescaling and negation. Allowing additional blocks alone cannot force an unrestricted point finder off that rational subspace.

The case where the **unique** lowest coefficient is $1$ is more instructive than two coefficients $1$. Consider

$$Y:\quad \operatorname{Nm}(X)+N\big(\operatorname{Nm}(Y_1)+\operatorname{Nm}(Y_2)\big)=0.$$

Every primitive integral projective point has $r\mid X$ coordinatewise. If $N\nmid X$ coordinatewise it exposes $r$. The two-block padding admits an explicit rational solution for **every** prescribed $X$. Take $h=\eta_0-\eta_1$, with trace zero and $S_2(h)=-\ell$ by the trace matrix above. Set

$$t=\frac{-\operatorname{Nm}(X)/N-\operatorname{Nm}h}{S_2(h)},\qquad Y_1=t+h,\qquad Y_2=-t.$$

Indeed $\operatorname{Nm}(t+h)-t^3=S_2(h)t+\operatorname{Nm}h$ is linear in $t$. This works just as well for an arbitrary scalar target in a sum of two cubic norms. For *primitive integral* $X$, clear $D=\operatorname{den}(t)$. The returned coordinates are primitive: primes dividing $D$ miss the scalar $Dt$, and other primes cannot divide every coefficient of $DX$. Since $\ell$ is a unit modulo $N$,

$$\gcd(N,\text{coefficients of }DX)=\gcd(N,D)=N/\gcd(N,\operatorname{Nm}X).$$

So this intermediate cubic both has an efficient rational section and retains a genuine factor-exposing **branch**. The section reaches that branch exactly when its input already has informative norm. Its other branch contains nonzero $X$, not only the obvious $X=0$ plane. Given $s$, one can choose $X$ primitive with $s\mid\operatorname{Nm}X$: lift a nonzero zero divisor modulo $s$ and divide out integer content, which is prime to $s$. The factor-exposing point problem on this padding is again equivalent to splitting the mixed modulus. By contrast $\operatorname{Nm}(X)+\operatorname{Nm}(Y)+N\operatorname{Nm}(Z)=0$ has a canceling pair of units at $r$; both the finite-field norm and the same two-norm section allow primitive solutions with no such vanishing requirement on $X$.

A general coefficient test covers rational-line, blowdown and determinantal parametrizations that preserve this particular extraction. Suppose integer polynomial coordinates $(\mathbf A(T),\mathbf C(T))$ give projective points on a cubic with identity $\operatorname{Nm}(\mathbf A)\equiv0\pmod N$; divide out their joint integer coefficient content. At $r$, $K\otimes\mathbb F_r(T)$ is a field, so every coefficient of every $A_i$ is divisible by $r$. A coefficient not divisible by $s$ already factors $N$. Otherwise all $A_i$ vanish identically modulo $N$. For primitive output to have $N\nmid\mathbf A$ at a parameter, *every* projective coordinate must have vanished at that parameter modulo $s$ before primitive normalization. At least one coordinate polynomial is nonzero modulo $s$ by the content normalization. For uniform parameters modulo $s$, this event has probability at most $D/s$, $D$ the maximum total degree. Coefficients may depend on $N$. The same argument applies after clearing denominators in a rational parametrization. For a map directly to the torus, write $u=A(T)/H(T)$ with $\operatorname{Nm}A=H^d$ and remove joint integer content. Then $H$ is not identically zero mod $r$; either $\gcd(N,\operatorname{content}H)=s$ or $s\mid H(T)$ with probability $\le\deg H/s$. A regular polynomial family on affine space with $H=1$ is constant: over the splitting field the product of the coordinate polynomials is $1$.

These statements test a given chart and uniform parameters, not arbitrary arithmetic circuits, nonuniform parameter selection, or all possible cubic equations. Free singular matrices on a determinantal cubic (equivalently on its block antisymmetric Pfaffian presentation) do not imply a singular matrix in the multiplication algebra of $K$ at $s$. Imposing the latter condition with nonzero $X\bmod N$ recovers the norm-zero gcd above. The Severi–Brauer variety of the cyclic algebra $(K/\mathbb Q,\sigma,N)$ has no $\mathbb Q_r$-point because $N$ is not a local norm. With parameter $N^{3m}$ it splits explicitly via $j=N^m\sigma$ on $K$ and provides a projective plane, without the required integrality. A rational parametrization of a del Pezzo or conic/Châtelet bundle followed by projection to one of the locked models is subject to the same coefficient test on its domain of definition. We have no general impossibility theorem for a nonparametric point algorithm. A circle-method asymptotic or qualitative weak approximation is not such an algorithm: one needs uniform polynomial bit time on this varying bad-reduction model, and a point integral on the exposing branch, not just a rational point. Unlike [five-variable isotropy](../claims/unconditional-five-variable-isotropy.md), none of these constructions solves that additional requirement.

A concrete missing algorithm would sample primitive points on the nine-variable $Y$ with inverse-polynomial probability that their $X$-block is nonzero at $s$. For comparison, among all residues of zero norm at a split $s$, the nonzero fraction is $1-1/(3s^2-3s+1)$. All zero-norm residues at the inert $r$ vanish. There is no need to identify the unknown prime to *test* a returned point; the missing step is sampling the primitive branch, not verifying it.

## Complementary fields: every point on a smooth cubic factors

Use two prime-conductor cyclic cubic fields, with opposite local types:

| | $s$ | $r$ |
|---|---|---|
| $K$ | split | inert |
| $L$ | inert | split |

Take $X\in K$, $Y\in L$. For nine variables let $Z$ run over all of $L$; for eight let $Z$ run over the span of the first two vectors of a fixed integral basis of $L$. This rank-two embedding stays injective over every residue field. Put

$$F_0(X,Y,Z)=\operatorname{Nm}_K X-N\operatorname{Nm}_L Y-N^2\operatorname{Nm}_L Z.$$

For **any** integral homogeneous cubic $H$, every primitive zero of $F=F_0+N^3H$ has $\gcd(N,\text{all coefficients of }X)=r$. First $r\mid X$ coordinatewise since $K$ is inert there. If also $s\mid X$, its norm vanishes modulo $s^3$. Reducing the equality modulo $s^2$ then gives $s\mid\operatorname{Nm}_L Y$, hence $s\mid Y$ coordinatewise. Its term now vanishes modulo $s^3$, which forces $s\mid\operatorname{Nm}_L Z$, hence $s\mid Z$ too. This contradicts primitivity. There is no exception for $X=0$, no imposed branch condition and no probabilistic choice of output. The same proof, dropping $Z$ and $H$, applies to the six-variable equation.

### A rational point exists

In these fields every completely split rational prime is a **rational norm**, including when a prime ideal above it is nonprincipal. Here is an elementary proof in odd prime degree $d$. A class fixed by $\sigma$ satisfies $\sigma I/I=(a)$. Then $\operatorname{Nm}a=\pm1$; choose its sign to obtain $+1$. Hilbert 90 gives $a=\sigma b/b$, so $I/(b)$ is an invariant fractional ideal. At every unramified prime its valuations are constant on the full Galois orbit, giving a rational-principal contribution. The only ramified prime ideal is principal as well: $\operatorname{Nm}_{\mathbb Q(\zeta_\ell)/K}(1-\zeta_\ell)$ has absolute norm $\ell$. Hence $\mathrm{Cl}(K)^\sigma=1$. Every other orbit has size $d$, so $h_K\equiv1\bmod d$. For $P\mid s$ of degree one, put $e=\operatorname{ord}[P]$. A generator $g$ of $P^e$ can have its sign chosen so $\operatorname{Nm}g=s^e$, and $\gcd(e,d)=1$. Write $ej+dk=1$; $a=g^j s^k$ has norm $s$. Apply this also in $L$ to get $b$ of norm $r$. Then $(X,Y,Z)=(a,1/b,0)$ solves $F_0=0$, and solves $F=0$ whenever $H|_{Z=0}=0$. This proves solubility without an assumption about a multinorm torus.

The construction with the factors supplied admits a polynomial bit bound, not merely an unspecified rational witness. Here are details if one wants to invert the reduction without a class-group oracle. Use $b_0=c_d\Delta_K^{1/(2d)}$, $B_0=b_0^d$ and $M=\lceil B_0(1+\log B_0)^{d-1}\rceil$ as in the collision proof. Every ideal class has an integral representative of norm $\le B_0$: apply the same short-vector argument to an arbitrary ideal, scaling by its norm to the power $-1/d$. Hence $h_K\le M$.

There is also a uniform polynomial log-radius $R=O_d(M(1+\log B_0))$ for balancing *any* principal generator. To see this without a regulator estimate, for each $j<d$ let $v=\mathbf e_j-\mathbf e_d$. At $k=0,\ldots,M$, apply Minkowski to the lattice $\mathcal O_K$ scaled diagonally by $2^{-kT v_i}$, $T=\lceil2d(1+\log_2 B_0)\rceil$. Obtain integral $a_k\ne0$ with

$$b_0^{1-d}2^{kT v_i}\le|\tau_i a_k|\le b_0\,2^{kT v_i}.$$

The lower bound uses $|\operatorname{Nm}a_k|\ge1$. Two of the $M+1$ principal integral ideals $(a_k)$ of norm $\le B_0$ coincide. Their quotient is a unit whose base-two log vector differs from $(k-k')T v$ by at most $\log_2 B_0$ in each coordinate, with $k>k'$. The $d-1$ resulting vectors are independent by strict diagonal dominance of their first $d-1$ coordinates, and have sup length $O_d(MT)$. Their parallelepiped gives the claimed log-covering radius; one need not find these units to use the bound.

For each $1\le e\le M$ prime to $d$, test the ideal $A=P^e$ of norm $n=s^e$ for an element of absolute norm $n$. If it is principal, some generator has all $\log_2|\tau_i g|-(\log_2 n)/d$ bounded by $R$. Enumerate the integer shifts $(k_i)$ of sum zero and sup size $\le R+d$; rounding the first $d-1$ logs finds one for which $|2^{-k_i}\tau_i g|\le 2^d n^{1/d}$ throughout. In each rescaled lattice every nonzero difference has Euclidean length at least $\sqrt d\,n^{1/d}$ by the norm divisibility in $A$ and AM–GM. A constant enlargement of the target box therefore contains $O_d(1)$ lattice points. Fixed-dimensional lattice enumeration finds them in polynomial bit time. For exact rational implementation approximate the rescaled basis matrix $E$ by a rational $E'$ with $\|(E'-E)E^{-1}\|_\infty<1/4$, and use a constant-enlarged rational radius. Cofactors and $|\det E|=n\sqrt{\Delta_K}$ give a polynomial precision bound in $R+\log n+\log\ell$; isolate the fixed-degree real embeddings to that precision. Check each enumerated element's norm exactly. There are polynomially many shifts and powers for fixed $d$ and $\ell=\operatorname{poly}(\log N)$. The order of $[P]$ is an eligible $e$, so one test succeeds; the Bézout step above completes the known-factor algorithm.

### Make the cubic smooth without changing the extraction

The bare nine-variable $F_0$ is geometrically singular: each ternary product of three linear factors has zero gradient whenever at least two factors vanish. We modify its coefficients **without** changing $F_0\bmod N^3$ or its soluble $Z=0$ section. For any cubic étale algebra $E$ define, over $\mathbb Z[1/6]$,

$$C_E(U,v)=\operatorname{Nm}_E U+\tfrac v2\operatorname{Tr}_E(U^2)+v^3/6.$$

Over a splitting field write $U=(u_1,u_2,u_3)$ and $S=\sum u_i$. Let $A_0=S$ and $A_i=2u_i-S$ for $1\le i\le3$. Then $\sum A_i=0$, $\sum A_i^2=4\sum u_i^2$, $\sum A_i^3=24u_1u_2u_3$. Consequently

$$24 C_E(U,v)=\sum_{i=0}^3(A_i+v)^3.$$

The four linear forms in $(u_1,u_2,u_3,v)$ are independent (determinant $\pm16$). Pick a small prime $t\nmid6N\ell_K\ell_L$; for a semiprime, seven fixed primes above $3$ suffice for this scan. Prescribe $F$ modulo $t$ to be

$$C_K(X,Z_1)-N C_L(Y,Z_2)+
\begin{cases}0&\text{eight variables},\\ Z_3^3&\text{nine variables}.\end{cases}$$

Its difference from $F_0$ vanishes identically on $Z=0$. Divide the coefficient difference by $N^3$ modulo $t$ and lift coefficientwise to an integral $H$ with $H|_{Z=0}=0$. In geometric coordinates at $t$, the resulting $F\bmod t$ is a diagonal cubic in eight or nine independent linear forms, all coefficients nonzero. Its partial derivatives have no nonzero common projective zero since $t\nmid 6N$. Thus $F$ is smooth over $\overline{\mathbb Q}$ (the homogeneous gradient resultant is nonzero modulo $t$). This construction uses the fields and $N$, not the two factors, nor roots of the fields over $\mathbb F_t$.

Under the GRH menu guarantee, enumerate ordered *small prime-conductor* pairs for the two orientations. On at least one pair any rational point from a point finder for smooth soluble eight- or nine-variable cubic forms splits the semiprime. On the given complementary-field promise this argument is unconditional. Two fixed distinct prime conductors already give complementary types, in either orientation, on asymptotic fraction $8/81$ of balanced prime pairs by fixed-modulus prime progressions. Like the [near-split Witt-space reduction](../claims/fixed-witt-space-factoring-hardness.md), the reduction applies to adversarial point choices. Adding a fourth $Z$ coordinate while inferring $s\mid Z$ solely from a cubic congruence $G(Z)=0\bmod s$ would invalidate that inference: Chevalley–Warning gives a nonzero zero of every homogeneous cubic in at least four variables over $\mathbb F_s$. This says nothing about polynomial-time point search in ten variables.

### Unconditional coverage via Shanks pairs

For the smooth-cubic reduction we can *drop* the small-discriminant requirement on the fields. Remove inputs divisible by $2$ or $3$ by trial division and handle squares separately. Independently sample $A,B$ uniformly modulo $N$, take integer representatives, and set

$$a=3A+1,\qquad D(v)=v^2+3v+9,\qquad b=D(a)B,\qquad f_v(T)=T^3-vT^2-(v+3)T-1.$$

The [Shanks identity](../claims/shanks-cubic-explicit-aggregate.md) gives $\operatorname{disc} f_v=D(v)^2$. The polynomial is irreducible over $\mathbb Q$ for every integer $v$ by the rational root test at $\pm1$, so its field is cyclic cubic. Crucially, $\gcd(D(a),D(b))=1$: the latter is $9\bmod D(a)$ and $3\nmid D(a)$. The two fields have disjoint finite ramification. A proper gcd of $D(a)D(b)$ or either individual factor with $N$ already splits $N$; discard a trial with a nonunit and no such gcd. Use the **power bases** of the two monic polynomials in all public norm forms. Their orders are maximal locally at the primes of $N$ on the retained trials, since their discriminants are units there. This computation does not require an integral basis, a field conductor, or the factorization of a discriminant.

At a prime $w\ge5$, a root $x\notin\{0,-1\}$ determines $v=(x^3-3x-1)/(x^2+x)$. The transformation $x\mapsto-1/(1+x)$ has order three and cycles its fiber: a nonfixed root yields three distinct roots of $f_v$. Its $h_w$ fixed roots solve $x^2+x+1=0$, with $h_w=2$ for $w=1\bmod3$ and $0$ otherwise; each gives its own ramified parameter $v=3x$. Thus precisely $S_w=(w-2-h_w)/3$ residues split, $I_w=w-h_w-S_w$ are inert and $h_w$ are ramified. In particular $S_w/w\ge1/7$ and $I_w/w\ge1/2$. The first parameter is uniform modulo $N$; conditional on it being unramified at both factors, the second is uniform modulo $N$ since multiplication by $D(a)$ is invertible. CRT gives the **unconditional per-trial** probability $S_s I_r I_s S_r/N^2\ge1/196$ of one specified complementary orientation. No Frobenius type has to be recognized by the algorithm.

A split prime need not itself be a rational norm in a field with several ramified primes. The following simultaneous repair proves global solubility on every complementary trial. Let $M_K=D(a)^6$, $M_L=D(b)^6$; they are coprime, prime to $N$, and contain their respective abelian field conductors (the conductor divides the field discriminant, which divides the polynomial discriminant). Choose by Dirichlet a prime $u$ satisfying

$$u\equiv s^{-1}\pmod{M_K},\qquad u\equiv r\pmod{M_L},\qquad u\equiv1\pmod N.$$

This prime is only an existence device. Its Frobenius in $K$ agrees with that of $s$ inverted, and in $L$ with that of $r$, so it splits in both by the cyclotomic description of abelian extensions. At every ramified prime of $K$, $su\equiv1\bmod M_K$ is a local scalar cube (Hensel at $1$, including at $3$ since the modulus contains at least $3^3$ if needed). At $s,u$ the algebra splits; elsewhere $su$ is a unit at every unramified prime and unramified norms surject on units. The real norm is onto. Thus $su$ is everywhere a local norm from $K$. The identical argument for $r/u$ in $L$ uses its congruence to $1\bmod M_L$, and splitting at $r,u$. The **cyclic Hasse norm theorem**, applied separately to these two cyclic extensions, gives elements $\alpha,\beta$ of rational norms $su,r/u$. Then $(\alpha,1/\beta,0)$ is a rational projective point. Neither a norm generator nor $u$ is public or used to construct the cubic.

Smoothing uses the same $N^3H$ and Hadamard formula. Now choose the first prime $t\nmid 6ND(a)D(b)$: the excluded product has $O(\log N)$ bits, so a sieve through polynomially many small primes suffices. Form coefficients have $O(\log N)$ bits via multiplication modulo the two displayed monic cubics. On each complementary trial the target is smooth and soluble, and every returned point splits $N$. On other trials the oracle may return nonsense or the form may be insoluble; impose the solver's polynomial time bound, verify the gcd and repeat. This is an algorithmic implication from a polynomial-time solver on soluble instances, **not** a claim that every query is guaranteed soluble. A solver succeeding with constant probability on each promised input suffices; all accepted factors are verified.

Polynomial witness *length* can also be justified for these larger discriminants. Linnik's least-prime theorem gives $u\le(M_K M_L N)^{O(1)}=N^{O(1)}$. For the known norm $n=su$ take a fractional ideal $I$ of that norm using primes above $s,u$; for $n=r/u$ use a quotient at $r,u$. If $x$ has norm $n$, the norm-one fractional ideal $I/(x)$ is $C/\sigma C$ for some fractional ideal $C$: rational-prime by rational-prime its valuation vector has sum zero on a single Galois orbit, hence is a cyclic difference. Replace $C$ in its ideal class by integral $J$ with norm $O(\sqrt{\Delta})$ by Minkowski. Then $I\sigma J/J$ is principal of norm $n$, with rational denominator dividing $u\operatorname{Nm}J=N^{O(1)}$. The defining Shanks root $\theta$ is a norm-one unit, and the log vectors of $\theta,\sigma\theta$ are independent: the first is nonzero, and cyclic permutation on the real sum-zero plane has no real eigenline. Their coordinates are $O(\log N)$ by the monic root bound applied to $\theta$ and its inverse. Multiplication by these units therefore balances a principal generator so all conjugates are at most $n^{1/3}\exp(O(\log N))$. A sign fixes its norm. Passing to the power basis costs at most the order index and the inverse Vandermonde bounds, also $N^{O(1)}$. Hence the soluble section has a polynomial-bit witness. This height argument is not an efficient algorithm for finding it in the larger fields.

## Finite enumeration

[Standalone check](../checks/cubic_norm_shell_descent.py), run as `python3 checks/cubic_norm_shell_descent.py`. All degrees use **the same comparison cutoff $B=8\ell$**. This is stricter than the uniform existence bound in degrees 5 and 7. Counts are exact integral elements, not counts modulo units, Galois, or signs. The input factors are known to the enumeration. The two $K_7$ cases at $143$ and $221$ have identical counts because their split prime is the same. In every displayed mixed field the smallest positive successful exponent is $1$, except for $K_{163}$ at $1009\cdot1013$, where it is exactly $2$. In the latter, the class group is $(\mathbb Z/2)^2$ and there is no off-center principal allocation at $m=1$ even without a height cutoff. The tangent section misses both this $m=2$ shell and several populated $m=1$ shells.

The check enumerates the allocations above modulo cyclic rotation, tests principality with PARI and certifies the class and unit data with `bnfcertify`. Multiplying any fundamental unit of norm $-1$ by $-1$ gives a basis of the norm-$+1$ units (the odd-degree torsion sign has norm $-1$). For each principal allocation the archimedean cut is a translated simplex in their log lattice. Isolated real algebraic roots and MPFI bound all logs. Rounding each of the first $d-1$ log coordinates at scale $2^{45}$ and making the last their negative sum gives integer inequalities. The inverse log matrix bounds the exponent box; the check counts inner and outer integer inequalities using the propagated error and requires identical membership. For the shared outer simplex it eliminates coordinates exactly: after $k$ columns are eliminated, an extreme nonnegative dependence among their rows has support at most $k+1$, so larger-support Fourier–Motzkin pairs are redundant. Each surviving Galois orbit has $d$ members except the central ideal. The tangent counts come from a separate exact binary positive-definite search: enumerate trace-zero elements in $R_\ell^aP_i^t$ of the required norm, using $\operatorname{Tr}(h^2)\le3(B\ell^as^t)^{2/3}$. No equidistribution or numerical frequency estimate enters these counts.

Exact stdout:

```text
Python 3.14.8 PARI 2.19.0 Sage 10.10 NumPy 2.5.4
N d ell split h m off-principal-ideals off-points on-points tangent-off
1022117 3 7 1009 1 1 9 1245 139 3
667 3 61 23 1 1 9 120 10 0
323 3 73 17 1 1 9 84 10 0
221 3 7 13 1 1 9 1242 139 12
143 3 19 11 1 1 9 528 61 9
143 3 7 13 1 1 9 1242 139 12
667 3 7 29 1 1 9 1251 139 6
1022117 3 163 1009 4 1 0 0 28 0
1022117 3 163 1009 4 2 9 330 28 0
1022117 5 101 1009 1 1 125 54760 446 -
667 5 11 23 1 1 125 799840 6396 -
323 5 101 17 1 1 125 54825 446 -
221 5 61 13 1 1 125 50990 396 -
143 5 191 11 11 1 10 4040 421 -
1022117 7 379 1009 1 1 1715 276521 176 -
667 7 211 23 1 1 1715 1026242 617 -
323 7 29 17 1 1 1715 77778218 45452 -
221 7 421 13 1 1 1715 189007 92 -
143 7 379 11 1 1 1715 276339 176 -
143 control: numerator gcd, reduced denominator, primitive |Nm(v)|, norm gcd: 11 13 2197 13
prime controls: N=1013 inert, N=13 split; norm-p^3 ideal orbits: 1 10
trace-zero norm roots on P^1(F_11), P^1(F_13): 0 3
residue norms: prime, zero fiber, each nonzero fiber: 11 1 133
residue norms: prime, zero fiber, each nonzero fiber: 13 469 144
padded chart: X, Y, gcd= 11*x + 33 121 11
padded chart: X, Y, gcd= 143 20449 143
two-norm section: X, t, primitive X-block gcd= 1 1002/1001 143
two-norm section: X, t, primitive X-block gcd= x + 3 78/77 11
grid: N ell L m norm-of-colliding-ideal= 1022117 7 1 1 1
grid: N ell L m norm-of-colliding-ideal= 1022117 163 2 2 1
complementary: N K L prime-ideal-orders primitive (X,Y)= 1022117 163 67 2 1 (14229611, -939051, 1910518, 115026, -17153, 18162)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 5 1 1013
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 5 1 1013
complementary: N K L prime-ideal-orders primitive (X,Y)= 667 61 7 1 1 (-87, 29, -29, -9, -8, 3)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 41 6 29
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 41 6 29
complementary: N K L prime-ideal-orders primitive (X,Y)= 323 73 97 1 1 (-19, 19, 19, -7, 1, -2)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 139 102 19
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 139 102 19
complementary: N K L prime-ideal-orders primitive (X,Y)= 221 7 73 1 1 (-34, -34, 17, -5, 2, -1)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 43 10 17
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 43 10 17
complementary: N K L prime-ideal-orders primitive (X,Y)= 143 19 7 1 1 (-13, 0, 13, -4, -5, 3)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 83 65 13
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 83 65 13
Shanks parameters: prime split inert ramified= 5 1 4 0
Shanks parameters: prime split inert ramified= 7 1 4 2
Shanks parameters: prime split inert ramified= 11 3 8 0
Shanks parameters: prime split inert ramified= 13 3 8 2
Shanks parameters: prime split inert ramified= 1009 335 672 2
Shanks parameters: prime split inert ramified= 1013 337 676 0
Shanks 187: a=13 b=0 repair-prime=19 primitive (X,Y)= (3553, 4199, -323, 478, -4, -65)
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 8 19 2 17
smooth Jacobian: variables, t, det(change) mod t, X-block gcd= 9 19 2 17
```

The prime controls distinguish existence from extraction: a lone inert prime admits no off-sublattice point; at a lone split prime an off-sublattice denominator can be divisible by the entire input, not a proper factor. In the supplied $143$ example the primitive Hilbert-90 direction has norm $2197=13^3$, so a single determinant gcd already returns $13$. The `grid` rows construct witnesses independently of the principal-ideal and unit enumeration used to count them.

For each complementary example the program constructs both integer cubic forms, checks the displayed primitive point with $Z=0$, and differentiates the actual forms modulo $t$. It computes a change of basis $M$, prints its nonzero determinant, and verifies the polynomial identities $(M^t)^{-1}\nabla F=(3c_i (M\mathbf v)_i^2)_i$ with every $c_i\ne0$. Thus the Jacobian check is geometric, not merely a scan of $\mathbb F_t$-rational points. In these tests $t$ splits in both fields so the diagonalizing matrices lie in $\mathbb F_t$; the public smoothing proof requires only an étale auxiliary prime.

In the $187$ control $f_{13}$ has field discriminant $217^2$ and $f_0$ has field discriminant $9^2$. The split $s=11$ is not even a local norm from the first field at $7$: a unit norm reduces to a cube at a totally ramified prime, while $11^2\not\equiv1\bmod7$. A repair prime $u=19$ works: $\operatorname{Nm}_{K}(-x^2+13x+11)=11\cdot19$, and $\operatorname{Nm}_{L}(3x^2+x+13)=17\cdot19^2$. These targets meet the actual local norm conditions; the larger CRT progression above is sufficient, not necessary. The factor in both primitive points is $17$.
