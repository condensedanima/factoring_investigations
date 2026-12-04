---
id: frobenius-dependency-hyperbola-counterexample
title: A public two-term dependency makes the MFCS 2016 Frobenius exponent identically zero
kind: counterexample
status: proved
quantifier: "every pair of distinct odd primes p<q, N=pq; Conjecture 3 under the published definition of a nondegenerate dependency"
assumes: []
depends_on: []
superseded_by: null
tags: [Frobenius, factoring, algebraic-dependency, explicit-counterexample]
---

Refutes the universal nonvanishing in [Agrawal–Saxena–Srivastava, §5 Conjecture 3](../papers/frobenius-and-dependencies.md) with the definition immediately preceding Proposition 1.1. They call a polynomial nondegenerate if at least one nonzero monomial $X^iY^j$ has $i\ne j$. Take

$$f(X,Y)=X^2Y-NX=X(XY-N).$$

Both monomials meet that definition, $f(p,q)=0$, the degree is 3, the sparsity is 2, and the coefficient bound $N^{O(d)}$ in Theorem 1.2 holds. But the integer exponent in Conjecture 3 is identically zero: the term with $(\alpha,\beta)=(2,1)$ contributes $p q^{e+1}$, and the one with $(1,0)$ contributes $-Nq^e$. Thus the required nonzero residue modulo $(q^{r-1}-1)/(q-1)$ never occurs, whatever values of $e=\log_{q,r}p$ exist. No equidistribution conjecture addresses this cancellation. In Algorithm 3 the two bases are even identical ($\alpha-\beta=1$ for both) and the two exponents sum to zero; on units their product is 1.

More generally the exponent is $f(q^e,pq^{1-e})$ in the appropriate localization, always an evaluation on the same hyperbola $XY=N$. The substitution $g(X)=X^d f(X,N/X)$ vanishes identically precisely when $XY-N$ divides $f$ over $\mathbb Q[X,Y]$ (the kernel of substitution into $\mathbb Q[X,X^{-1}]$). A necessary repair is to require $g\ne0$, which itself is easy to check. Given such an $f$ of polynomial degree and polynomial coefficient bit length, find all integer roots of $g$ by polynomial-time univariate factoring and test gcds; $p$ is one of the roots. Finding that extra relation from $N$ alone, or proving a faster sparse algorithm after the repair, is not done here. This example does not contradict every application of the authors' algorithm, or refute the conditional logic of their theorem.