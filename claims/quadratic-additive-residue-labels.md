---
id: quadratic-additive-residue-labels
title: Quadratic masks label additive residues modulo a hidden divisor
kind: theorem
status: audited
quantifier: "every odd N>=3, any nonempty list of unit selectors, every input residue, and every positive error target"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, additive-period, quadratic-characters, randomized-encoding]
---

Let $R=\mathbb Z/N$. For public units $D_1,\ldots,D_s$, put
\[
 m=\prod_{r\mid N\text{ prime}:\ (D_1/r)=\cdots=(D_s/r)=1} r .
\]
The empty product is 1. There is a classical sampler $K(x)$, using only arithmetic in $R$ and **separate quadratic algebras** over $R$, with the following two properties.

* Its output law depends exactly on $x\bmod m$ in the sense that equal residues have identical laws; for distinct residues the laws are separated as below.
* A single, not necessarily efficient, decoder of its output has error at most $\delta$ for **each** $x$ in recovering $x\bmod m$. Neither sampling nor choosing the parameters requires $m$ or any prime factor.

Consequently for any input laws $P,Q$, writing $P_m,Q_m$ for their reductions modulo $m$, the output distance is between $\mathrm{TV}(P_m,Q_m)-2\delta$ and $\mathrm{TV}(P_m,Q_m)$. This is a randomized label of an **additive** quotient, not a single quadratic sign or an algorithm to read the label. Compare the multiplicative zero test [[cyclic-frobenius-square-subgroup-probe]].

**One selector.** Write $E=R[u]/(u^2-D)$. Draw $b$ uniformly in $R^\times$, then $a$ uniformly in $R$ conditional on $h_x=(a+x)^2-Db^2$ being a unit. Return
\[
 (a,b,\ h_x w^2),\qquad w\text{ uniform in }E^\times.
\]
Use independent coins for every tag; do not disclose $w$. At a prime where $D$ is nonsquare, the unit condition holds for all $a$ and every base unit is square in the quadratic residue-field extension. At a split prime $r$ the test excludes just two values of $a\bmod r$ for fixed $b$. There $h_xw^2$ is uniform on a coset specified by the single Legendre sign of $h_x$: both split components have that sign. These statements still hold at prime powers: a unit is square iff its residue is square, by lifting with invertible derivative $2z$. CRT shows that **both** the shift-rejection law and the square-coset law depend only on $x$ at the selected residue primes, not on higher digits or on unselected primes.

Fix a different residue $y$ at a selected $r$, let $d=y-x\ne0\bmod r$, and choose $v^2=D\bmod r$ for analysis. Conditional on a tag at $x$, the two numbers $U=a+x+vb$ and $V=a+x-vb$ are uniform on ordered **distinct nonzero** elements of $\mathbb F_r$. This follows from invertible linear change of variables; the number of allowed $a$ is independent of the unit $b$. Compatibility with $y$ requires $U,V\ne-d$ and equal signs of $U(U+d)$ and $V(V+d)$. On $S=\mathbb F_r\setminus\{0,-d\}$ the sum of these signs is $-1$: the affine curve $z^2=t(t+d)$ has $r-1$ points by $(2t+d-2z)(2t+d+2z)=d^2$. Thus on ordered distinct $U,V\in S$ the sum of their sign products is $1-|S|$. The fraction of tags compatible with $y$ is at most
\[
 \frac{|S|(|S|-1)+1-|S|}{2(r-1)(r-2)}=\frac{(r-3)^2}{2(r-1)(r-2)}<\tfrac12 .
\]
In particular this also covers $r=3$. With $k$ independent tags the chance that any incorrect residue class of this selector is compatible is at most $N2^{-k}$. Checking support by exhaustive search gives a common information-theoretic decoder; no root extraction at the input modulus is in the sampling algorithm.

**Intersections without large extensions.** Draw $x_1,\ldots,x_s$ uniformly subject to $\sum x_j=x$ in $R$ (draw the first $s-1$ freely). Output $k$ tags for each $x_j$ with its own $D_j$. Let $m_j$ be the single-selector period. The vector $(x_j\bmod m_j)_j$ is uniform on a coset of the image of the kernel of summation. Prime by prime, if one share is unobserved at $r$, the observed shares there are uniform with no constraint. If all are observed their sum is prescribed modulo $r$. CRT, also on repeated powers, gives precisely the constraint $x\bmod \gcd_j m_j=x\bmod m$. Recovering the single-share residues with error at most $sN2^{-k}$ recovers this sum. Take $k=\lceil\log_2(sN/\delta)\rceil$. The TV bounds follow by data processing, first through this channel and then through the decoder.

**Cost.** All unit tests are base gcds or unit tests on a quadratic norm. For $t$ distinct odd primes $r_i$ in increasing order, $r_i\ge2i+1$, so $\prod(1-2/r_i)\ge1/(2t+1)$. Drawing $b$, accepting $a$, and drawing $w$ therefore each have success probability at least $(2t+1)^{-2}$: the unit probability for $w$ is locally $(1-1/r)^2$ or $1-1/r^2$. Expected cost is polynomial in $s,\log N,\log(1/\delta)$. Bounded circuits can use capped uniform draws and rejection with arbitrarily small additional TV, uniformly in $x$. For a two-prime modulus a unit of Jacobi sign $-1$ selects exactly one prime, even if the primes are very different in size.

[Exact small-ring, support and share controls](../checks/additive_selector_labels.py). Uses in [[quadratic-additive-factor-threshold-szk]] and [[additive-window-fourier-factor-extraction]].

Verified by the [cold arithmetic review](../log/additive-period-discovery.md#cold-review).
