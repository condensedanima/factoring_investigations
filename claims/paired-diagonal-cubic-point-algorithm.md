---
id: paired-diagonal-cubic-point-algorithm
title: A polynomial-bit point finder for diagonal cubics with paired coefficients in twelve variables
kind: theorem
status: proved
quantifier: "every fixed k >= 5, all nonzero integers b_i of joint gcd 1; a specified binary head and k scaled copies of the same binary cubic"
assumes: []
depends_on: [prime-values-of-primitive-diagonal-cubics]
superseded_by: null
tags: [diagonal-cubics, cubic-norms, lattice-reduction, rational-points]
---

Put $B(x,y)=x^3+2y^3$. There is an unconditional Las Vegas polynomial-bit algorithm finding a nonzero integral point on
\[
 B(x_0,y_0)+\sum_{i=1}^k b_i B(x_i,y_i)=0.
\]
At $k=5$ this is a twelve-variable smooth diagonal cubic with variable coefficients. No integer-factorization, norm-equation or point oracle is used. Distinct odd prime $b_i$ in particular need not admit any two-coordinate zero. The special paired coefficient pattern is essential to this proof; it is not a solver for arbitrary diagonals at any arity.

Use [[prime-values-of-primitive-diagonal-cubics]] to get $p=\sum b_i t_i^3>3$ prime, $p\equiv2\bmod3$. Work in the *fixed* field $K=\mathbb Q(\theta)$, $\theta^3=2$. Its integers are $\mathbb Z[\theta]$: only 2 and 3 can divide the index and $\theta$, respectively $\theta+1$, generates a totally ramified Eisenstein extension at those primes. The Minkowski ideal-class bound is $(4/\pi)(6/27)\sqrt{108}<3$, and the unique norm-two ideal is $(\theta)$, so the class number is one. The unique cube root of 2 modulo $p$ is $r=2^{(2p-1)/3}\bmod p$. The lattice with basis $(p,0,0),(-r,1,0),(-(r^2\bmod p),0,1)$ is the prime ideal mapping $\theta$ to $r$.

One can **find** a generator of norm $p$ in polynomial bit time. Balance any positive-real generator using powers of the fixed unit $\varepsilon=1+\theta+\theta^2$ so its real embedding lies between $p^{1/3}$ and $\varepsilon p^{1/3}$. The two other embeddings have modulus at most $p^{1/3}$. Inverse Fourier interpolation of the three conjugates bounds the coefficient sup norm by $(\varepsilon+2)p^{1/3}/3<2p^{1/3}$. Conversely each nonzero vector of the ideal has norm a nonzero multiple of $p$ and hence coefficient sup norm at least $p^{1/3}/\varepsilon$. After three-dimensional LLL, each Gram–Schmidt length is $\gg p^{1/3}$ by size reduction and the Lovász condition, starting at the shortest-vector lower bound. Enumerating the ball containing the coefficient box thus examines only a bounded number of vectors. Test the norm exactly; flip sign if needed.

Write the generator $g=u+v\theta+w\theta^2$. Multiplication by $v-w\theta$ cancels its quadratic coefficient, giving the binary identity
\[
 B(uv-2w^2,v^2-uw)=p B(v,-w)\ne0.
\]
The multiplier is nonzero since $p$ is not a rational integer cube. Use $(uv-2w^2,v^2-uw)$ for the head and $(-vt_i,wt_i)$ for the other pairs. This step explains why a known prime value of a general five-variable tail suffices *on this family*. It does not assume a global point before the prime search. With the $b_i$ independent indeterminates the family has no rational generic point: in the ordered monomial valuation every nonzero $B$ has valuation divisible by three, since the residue field $\mathbb Q$ has no cube root of $-2$, while the block weights have distinct valuation vectors modulo three.

[Proof and the two rank constraints in the hard norm section](../log/diagonal-search-wave.md); [explicit ideal and point controls](../checks/diagonal_search_wave.py). The unconstrained paired form does not recover the factor in [[smooth-cubic-point-search-factoring]].
