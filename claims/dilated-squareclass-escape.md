---
id: dilated-squareclass-escape
title: Constant-density escape from finitely many squareclasses on a concave quadratic
kind: lemma
status: proved
quantifier: "each fixed s >= 1; uniform in positive rational n,h and in every list of s rational squareclasses"
assumes: []
depends_on: []
superseded_by: null
tags: [Faltings, exceptional-characters, quadratic-forms]
---

For every fixed $s$ there are absolute constants $B_s<\infty$ and $c_s>0$ such that for all positive rational $n,h$ with $T=\sqrt{n/h}\ge B_s$ and **any** $s$ nonzero rational squareclasses, at least $c_s T$ distinct integers $1\le w\le T/2$ have $n-hw^2$ in none of the classes. All those values are at least $3n/4$. The constants do not depend on either coefficient or the classes. This is a theorem about all inputs, not a finite search. No effective value of $B_s$ is claimed or needed by the sampler.

Set $k=5s+1$. For each six-element subset $I\subset\{1,\ldots,k\}$ form the smooth projective model of the fixed curve
\[
 C_I:\quad y^2=\prod_{j\in I}(X-j^2).
\]
The six roots are distinct; the double cover of the line has genus two by Riemann–Hurwitz, with no ramification at infinity. By [Faltings’ theorem](https://doi.org/10.1007/BF01388432) the union $E$ of their finite rational $X$-coordinates is finite. It is crucial that these curves **do not vary** with $n,h$ or with the forbidden classes.

For each $1\le u\le T/(2k)$, consider the $k$ candidates $w=ju$. If all are in forbidden squareclasses, six lie in one class. On dividing their residuals by $hu^2$ they still have the same rational squareclass. The product of six representatives is a rational square, so $X=n/(hu^2)$ lies in $E$. The values of $X$ for different positive $u$ are distinct. Thus at most $|E|$ of these dilates fail, rather than a positive fraction. Each successful output $w$ has at most $k$ preimages. Taking, for example, $B_s=8k(1+|E|)$ and $c_s=1/(4k^2)$ proves the claim. For two forbidden classes only the fixed six-element subsets of $\{1,\ldots,11\}$ are involved.

A verifiable sufficient test on an individual dilate needs no factorization or description of the forbidden classes: compare two positive integer residuals $a,b$ by testing if $ab$ is a square. More than $s$ distinct classes certify that at least one avoids the unknown list. Failure of this certificate at any finite set of dilates gives no bound on $B_s$.
