---
id: fixed-ternary-blum-equivalence
title: Any point on a fixed ternary shell factors a Blum semiprime
kind: theorem
status: proved
quantifier: "all N=pq with distinct p and q both 3 mod 4; a binary-plus-ternary algorithmic equivalence for all distinct odd semiprimes"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, spinor-genus, ternary-forms, constructive-reduction]
---

Put $G=2x^2+2y^2+5z^2+2xz+2yz$. For $N=pq$ with both primes $3\bmod4$, there are exactly $4(q+1)$ points of content $p$ and $4(p+1)$ of content $q$ on $G=N^2$, and **no other points**. Any witness, however biased, yields a divisor by a gcd. Conversely the factors suffice to sample that shell exactly in expected polynomial time. This is a property of a **single fixed integral positive ternary form**, without growing coefficients, auxiliary constraints, a hypothetical statistic, or a success claim for our unrestricted sphere sampler.

The change of variables $(a,b,c)=(x+y+z,x-y,2z)$ identifies $G$ with the ordinary three-square norm on the index-four lattice $c\equiv2(a-b)\pmod4$. For odd sphere radius $s$, one coordinate is odd; when $c$ is even, membership here is equivalent to $c\equiv2\pmod4$. The change preserves content at all odd primes. On a primitive triple at odd radius place the odd coordinate first by a cyclic permutation. The [integral Hopf lift and primitive count](../log/2026-12-08-shell-to-factor.md#what-the-hopf-fiber-supplies) write the triple as $h i\bar h$ for an integral quaternion $h=A+Bi+Cj+Dk$ of norm $s$. The two even entries are $2(BC+AD)$ and $2(BD-AC)$ up to signs. Exactly one of $A,B,C,D$ is odd for $s\equiv1\pmod4$, and three are odd for $s\equiv3\pmod4$. Thus the two even entries are both $0\pmod4$ in the first case and both $2\pmod4$ in the second. An odd scaling preserves this bit.

The primitive count at radius $s$ is $6B(s)$, $B(s)=\prod_{r^e\parallel s}r^{e-1}(r-(-1/r))$, with $B(1)=1$. For $c$ even the fraction is $2/3$ by permutation symmetry. The eligible primitive radii $N/d\equiv3\pmod4$ for $d\mid N$ are exactly $p,q$. This gives the counts above. For the reverse algorithm choose the content according to those weights; at the corresponding prime radius take an exact ordinary square-radius sample and retain primitive points with $c$ even. The latter accepts with probability $(2/3)(r+1)/(r+2)$, then multiply by the chosen content and invert the lattice map.

For the companion $F=x^2+y^2+16z^2$ the opposite dyadic test holds: $r_F(N^2)=4[(p+1)(q+1)+1]$. The two lattices constitute one genus with equal automorphism-group sizes. The $G$ points have fraction $(p+q+2)/((p+2)(q+2))$ in the genus, so taking exact genus samples and retaining $G$ takes order $\min(p,q)$ trials. This is an asymptotic statement about **that filter**, not a lower bound on all algorithms for $G$.

For every distinct odd semiprime, an exact sampler for the *fixed binary* $u^2+v^2=N^2$ plus a witness finder for $G=N^2$ suffice. In a uniform Gaussian representation, inert prime factors divide both coordinates; at a split prime the exponent in one chosen Gaussian prime above it is independently uniform on $\{0,1,2\}$. The gcd is proper with probability $4/9$ when both split, $2/3$ when exactly one splits. Interleave these computations and verify every gcd; no residue classification of the factors is input. Factoring gives both samplers on this promise: Gaussian exponents directly, and for $G$ the same content construction with at most four strata. This establishes equivalence, **not** a polynomial-time algorithm for $G$ or factoring.

[Detailed proof, spinor comparison, and slowly growing ternary forms](../log/2026-12-08-spinor-content-factor.md). [Exact shell checks](../checks/spinor_content_factor.py). A.G. Earnest, [*Exceptional sets for spinor-regular ternary quadratic forms*, §4, Table 1, A1](https://math.colgate.edu/~integers/x29/x29.pdf#page=8), gives this genus. The represented-set classification alone does not give a point.
