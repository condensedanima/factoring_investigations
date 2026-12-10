---
id: quartic-cm-public-exponent-family
title: The scalar N minus one on quartic CM twists splits a counted family with rough local orders
kind: theorem
status: proved
quantifier: "every fixed epsilon>0, all sufficiently large X, primes X<p<=2X and X^(2+epsilon)<q<=2X^(2+epsilon)"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, elliptic-curves, complex-multiplication, prime-progressions]
---

Write $Y=X^{2+\epsilon}$. For $\gg_\epsilon Y/(\log X)^2$ distinct inputs $N=pq$ in the indicated octaves the following trial splits $N$ with probability at least $1/5$. Draw independent uniform $x,y\bmod N$, check units, set $D=(y^2-x^3)/x$ and check its gcd. On $E_D:y^2=x^3+Dx$ return the proper gcd, if any, of $N$ with the division polynomial $\psi_{N-1}(x,y)$. Doubling recurrences evaluate it in $O(\log N)$ ring operations because only a bounded interval of adjacent halved indices is needed at each level. All successful gcds are checked; neither group order is supplied.

For $p=a^2+b^2$, $a>0$ even and $b>0$ odd, one quartic twist at $p$ has order $m=(a-1)^2+b^2=p+1-2a$ by Gaussian CM. At $q\equiv3\bmod4$ every twist has order $q+1$ by cancellation of opposite character terms. Impose $q\equiv p^{-1}\bmod m$ and give $q+1$ a prime marker $z>X^\eta$ not dividing $N-1$. The selected twist's entire $p$-group is killed whereas the killed subgroup at $q$ has index at least $z$. Counting affine points with $xyD$ a unit in the actual raw sampler gives probability at least $1/4-o(1)$ at $p$, and $1-O(1/z+1/q)$ at $q$; CRT makes them independent.

For the input count, mark $p-1,p+1,q-1,q+1$ separately by primes in $(X^\eta,X^{2\eta}]$, $0<\eta<\min(1/40,\epsilon/12)$. The sum of reciprocal marker primes is bounded below by a constant. Intersect their distinct reduced classes with the CM conditions by CRT. Bombieri–Vinogradov at the $p$- and $q$-octaves handles $4uv$ and $2mwz$, respectively: the latter is $\ll X^{1+4\eta}<Y^{1/2-\kappa}$ for some fixed $\kappa>0$. For each $m$ at most $4\tau(m)$ Gaussian representations give $p$, so a divisor-weighted total error bound suffices; it follows from the ordinary averaged bound, Cauchy and divisor moments. Gaussian lattice counting discards the rare large marker primes common to $m$ and a neighbor, and each prime pair is counted boundedly often. The [full counting proof](../log/orthogonal-factoring-wave.md#counting-primes-without-taking-a-prime-values-conjecture) shows the four marks may miss any specified polynomial-size bit-length menu of nonzero polynomials in $N$ of polynomial degree and coefficient length. It also removes all $p$ for which any of the four twist orders has no prime factor larger than $\exp(\sqrt{\log X})$ by Rankin's smooth-number bound and the Gaussian representation bound. This does not compare with all choices of curves in ECM.

The exhibited proportion is only $\gg1/X$. See [[quartic-cm-affine-scalar-ceiling]] for the limiting upper bound, and [[cubic-torus-public-exponent-factorer]] for a different public exponent construction. [Exact division-polynomial and affine group-law checks](../checks/orthogonal_factoring_wave.py).
