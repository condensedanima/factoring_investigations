---
id: smooth-cubic-point-search-factoring
title: Factoring reduces to finding any rational point on a smooth cubic in eight or nine variables
kind: theorem
status: proved
quantifier: "all distinct-prime semiprimes, separately for 8 and 9 variables"
assumes: []
depends_on: ["complementary-norm-valuation-lock","shanks-cubic-explicit-aggregate"]
superseded_by: null
tags: ["factoring","cubic-hypersurfaces","rational-points"]
---

A polynomial-time point finder on smooth, rationally soluble cubic forms in eight variables, or separately in nine variables, gives a randomized polynomial-time algorithm for semiprime factoring. On a successful construction trial every rational point exposes the same factor. No distribution or height condition is imposed, apart from the time to read the answer. The solver may succeed with constant probability. Other trials can violate the promise; enforce the solver's time bound and verify the factors.

Strip $2,3$ and handle squares separately. Draw independent $A,B\bmod N$ and take $a=3A+1$, $b=D(a)B$, where $D(v)=v^2+3v+9$. Shanks's $f_v=T^3-vT^2-(v+3)T-1$ is irreducible over $\mathbb Q$ by the rational-root test; its discriminant is $D(v)^2$ (see [[shanks-cubic-explicit-aggregate]]). Since $3\nmid D(a)$ and $D(b)\equiv9\bmod D(a)$, the cyclic fields have disjoint ramification. Try discriminant gcds with $N$ and discard nonunit trials if no proper gcd is found. The power-basis orders are locally maximal at the input primes on the retained trials.

At $w\ge5$, a root outside $0,-1$ determines the parameter. Under $x\mapsto-1/(1+x)$ the $h_w=0$ or $2$ fixed points with $x^2+x+1=0$ give distinct ramified parameters $v=3x$. Nonfixed triples give $(w-2-h_w)/3$ split parameters; the rest are inert. The split proportion is at least $1/7$ and the inert proportion at least $1/2$. The first parameter is uniform by CRT. Conditional on it being unramified at both primes, the second parameter is uniform modulo $N$ since $D(a)$ is a unit. Hence each specified complementary orientation occurs with unconditional probability at least $1/196$ per trial.

Write $F_0=\operatorname{Nm}_K X-N\operatorname{Nm}_L Y-N^2\operatorname{Nm}_L Z$ with two or three basis coordinates in $Z$. By [[complementary-norm-valuation-lock]], $F=F_0+N^3 H$ gives extraction and is soluble if $H|_{Z=0}=0$. Pick a small prime $t\nmid6ND(a)D(b)$; the forbidden product has $O(\log N)$ bits, so a polynomial-sized sieve suffices. Put
$$C_E(U,v)=\operatorname{Nm}_E(U)+\tfrac12 v\operatorname{Tr}_E(U^2)+v^3/6.$$
Prescribe $F\bmod t$ as $C_K(X,Z_1)-NC_L(Y,Z_2)$, plus $Z_3^3$ in nine variables. The difference from $F_0$ vanishes on $Z=0$; divide by $N^3$ modulo $t$ and lift to construct $H$. In split coordinates over $\overline{\mathbb F}_t$, with $S=\sum_i u_i$, we have $24C_E=(S+v)^3+\sum_i(2u_i-S+v)^3$. These linear forms have determinant $\pm16$. The partials of the resulting diagonal form have no nonzero common zero, so the gradient resultant is also nonzero over $\mathbb Q$. The cubic is computed from $N,a,b,t$; the prime used for Hasse-norm existence need not be found.

The [source proof](../log/2026-12-09-cubic-norm-shell-descent.md#unconditional-coverage-via-shanks-pairs) also bounds witness length via Linnik, Minkowski, and the two independent Shanks units. The bare six-variable norm ratio has the same reduction without the smoothness promise. [Finite check](../checks/cubic_norm_shell_descent.py): twelve geometric Jacobian certificates, including a trial where the split prime itself is not a local norm.
