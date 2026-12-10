---
id: polynomial-bit-cubic-gcd-escape
title: The avoiding point for a homogeneous gcd extractor can itself have polynomial bit length
kind: obstruction
status: proved
quantifier: "every fixed n >= 14, every smooth cubic and every explicit readout list as in ten-variable-cubic-all-points-gcd-obstruction"
assumes: []
depends_on: [ten-variable-cubic-all-points-gcd-obstruction, polynomial-height-cubic-congruence-lifts]
superseded_by: null
tags: [factoring, cubic-hypersurfaces, bit-complexity, height]
---

For $N=pq$ and a smooth cubic $G$ the coefficient procedure in [[ten-variable-cubic-all-points-gcd-obstruction]] either splits $N$, or there is a primitive avoiding point with
\[
 \log(2\|P\|_\infty)\ll_n\log(2H(G))+\log N.
\]
In particular, for $n\ge14$ one cannot rescue an all-points fixed polynomial gcd extraction merely by restricting attention to outputs of polynomial bit length. This is not a claim that there is an efficient machine producing the avoiding point, that *every* polynomial-time point solver avoids extraction, or that the point is near the minimum height. [[ten-variable-cubic-height-factoring]] imposes a stronger, genuinely different requirement.

Take the two residues on the nonlinear components off the discriminant and all normalized determinant zero sets as in the coefficient proof. **Every** lift of each chosen first-power residue on its component has the generic valuations: the specialized norm has its generic valuation on the whole residue disc, and each branch valuation is bounded below by its generic value. Their sum with residue degrees already saturates the norm. No further $p$-adic digits are needed even if an individual readout has a large generic valuation. Include the original coordinate functions among the tests as before. These two local classes have regular lifts, and their CRT modulus is just $N$.

Apply [[polynomial-height-cubic-congruence-lifts]] to the terminal form $g$ and this class. The number of strict minimizations times $\log N$ is $O_n(\log(2H(G)))$, since at each step the resultant loses valuation at **both** primes and the initial resultant is bounded by a fixed power of $H(G)$. Thus the terminal coefficients and the accumulated integer matrix both have log height $O_n(\log(2H(G))+\log N)$. Mapping back preserves the bit bound. The coordinate valuation equalities ensure primitive normalization preserves all readout valuation equalities. The degrees of the supplied tests enter the small-prime trial-division cutoff, not the bound here.

[Proof and scope for 10–13 variables](../log/quantitative-cubic-escape.md#why-first-power-residues-suffice-for-the-readouts); [actual short point and regular lifts](../checks/cubic_escape_height.py). The general coefficient obstruction is unbounded-height in ten through thirteen variables; no estimate in this argument changes that.
