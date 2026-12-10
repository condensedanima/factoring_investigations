---
id: noisy-crt-certificate-count
title: The rank-ten public CRT splitter certifies X to the 27/20 plus o(1) balanced products
kind: theorem
status: proved
quantifier: "every sufficiently large X; all distinct X<p<q≤2X, for the fixed default degree and public modulus schedule"
assumes: []
depends_on: [noisy-crt-orbit-factorer]
superseded_by: null
tags: [integer-factoring, CRT, list-decoding, prime-pairs]
---

For the *unchanged* six-prediction algorithm in [[noisy-crt-orbit-factorer]], the number of distinct $N=pq$, $X<p<q\le2X$, satisfying its rank-ten determinant certificate for at least one prediction and either prime is $X^{27/20+o(1)}$. In particular its actual polynomial-time success count is **at least** $X^{27/20-o(1)}$. The upper bound is only for the certificate; roots found by shorter-than-guaranteed vectors need not obey it. The lower bound survives a linear prime gap, no common long dyadic suffix of either sign, and failure on at least $2/15-o(1)$ of the coordinate log weight in **every** prediction for either prime. It also survives the rough-neighbor and augmented smooth-stage exclusions in the dependency.

In the shell write $G=\gcd(M,r-a)$, $r\in\{p,q\}$. The exact determinant test is
\[
 G^8>\sqrt{10}\,2^{9/4} R^{9/2}N^{15/10}M^{36/10}/r^5.
\]
Here $R\asymp X$ and $M$ lies between constant multiples of $X^{3/4}$ and $X^{3/4}(\log X)^3$ by the stopping rule and prime number theorem. Thus certification requires $G\gg X^{13/20}$ and is guaranteed at $G\ge X^{13/20}(\log X)^3$ for sufficiently large $X$: the exponent on the right after taking an eighth root is $(9/2+3+(3/4)(36/10)-5)/8=13/20$, and logarithmic overshoot costs at most $(\log X)^{27/20}$. These upper and lower threshold comparisons are uniform over the shell.

For the lower bound use a prefix $G_0$ of complete triples from the lower schedule, stopping just above $X^{13/20}(\log X)^3$. It exists since $13/20<3/4$. In the orbit count of [[noisy-crt-orbit-factorer]] use this $G_0$ instead of $X^{2/3+o(1)}$. The coefficient upper-bounding a single residue occupancy is now $2/(1-13/20)+o(1)=40/7+o(1)$, still strictly smaller than $7(0.97)$; hence the number of genuinely useful distinct pairs is $\gg P^2/\varphi(G_0)$, where $P\sim X/\log X$. The short-gap and shared-large-prime deletions still fit this positive margin (the latter cost $O_\theta(X+X^2/(G_0X^\theta))$). The dyadic suffix deletion costs $O(X+X^2/(G_0 X^{1/4}))$. All accepted pairs satisfy the *finite* determinant test.

For the upper bound let $M_+$ be the upper schedule and $V=\gcd(M_+,(p-q)(p+q))$. Every correct coordinate for either factor divides $V$. For any $D\mid M_+$, $V\equiv0\bmod D$ permits at most $2^{\omega(D)}$ classes for $q\bmod D$ at fixed $p$. Counting all integers, even nonprimes, therefore bounds the pairs with $V\ge V_0$ by $O((X+X^2/V_0)3^{\omega(M_+)})$. Since $\omega(M_+)=O(\log X/\log\log X)$, applying this with $V_0=c X^{13/20}$ gives the desired certified upper exponent. Apply it again with $V_0=X^{13/20}\exp(\log X/\sqrt{\log\log X})$: the discarded pairs are $o(P^2/\varphi(G_0))$, since $G_0$ exceeds its threshold by at most three $O(\log X)$ primes. On the remaining pairs the log weight of *any* agreement is at most $(13/20+o(1))\log X$, versus $(3/4+o(1))\log X$ in $M$. The wrong fraction is at least $1-(13/20)/(3/4)-o(1)=2/15-o(1)$. The linear-gap lower set is not relying on a dense sample of near-square inputs.

[Actual rank-ten program and exact finite certificate](../checks/direct_factor_construction.py). The count is proved analytically, not inferred from its fixtures or from the [unconditioned small panel](../checks/public_splitter_blind_panel.py). The earlier dyadic construction [[dyadic-midpoint-rough-semiprimes]] counts more inputs under a different modular promise. The point here is correcting wrong residues generated automatically from $N$.
