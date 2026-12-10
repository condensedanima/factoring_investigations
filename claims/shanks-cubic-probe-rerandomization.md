---
id: shanks-cubic-probe-rerandomization
title: One random Shanks parameter suffices for the worst-case cubic Frobenius readout
kind: theorem
status: proved
quantifier: "every distinct odd semiprime with factors greater than 7, every unramified oriented cyclic cubic and every Jacobi-negative singleton selector"
assumes: []
depends_on: [sporadic-frobenius-readouts-factor-semiprimes]
superseded_by: null
tags: [cubic-algebras, Frobenius, random-self-reduction, Shanks]
---

For the degree-three instance of [[sporadic-frobenius-readouts-factor-semiprimes]], a proposed classical statistic need only take the standard power-basis algebra of the **one-parameter family**

$$f_t(X)=X^3-tX^2-(t+3)X-1,\qquad \sigma X=-1/(1+X).$$

Choose $t$ uniformly modulo $N$ and keep unit $t^2+3t+9$ (a proper gcd is already useful). If the statistic has inverse-polynomial absolute gap on an inverse-polynomial fraction of these parameters conditional on split at the selected prime and inert at the other, it simulates the cubic readout on **every** target, including a two-conductor algebra it never saw. The statistic is tested on actual square versus masked samples with the same fixed selector, not on labeled primes. This statement is about the cubic query, not general factoring from degree three alone. The family is [Shanks's *The Simplest Cubic Fields*](https://doi.org/10.1090/S0025-5718-1974-0352049-8); the point here is the exact factor-free re-encoding needed to transfer an average gap.

Write $S(x)=-1/(1+x)$, of order three on the projective line. Its three translates have product 1 and pairwise-sum coefficient minus their sum minus 3. Thus their orbit polynomial is $f_t$ for $t=x+S(x)+S^2(x)$, outside the orbit of $0,-1,\infty$. The two fixed points solve $x^2+x+1=0$; the discriminant of $f_t$ is $(t^2+3t+9)^2$. At $r>3$ put $e=2$ for $r\equiv1\pmod3$ and $e=0$ otherwise. The numbers of unramified finite parameters of Frobenius translations $0,1,2$ are respectively

$$ (r-e-2)/3,\quad (r+1-e)/3,\quad (r+1-e)/3.$$

For translation zero count the $r+1$ rational points of the projective line, minus $e$ fixed points and the indicated orbit of three, then divide by 3. For the other two translations count geometric solutions of $x^r=S(x)$ or $x^r=S^2(x)$. The equations $x^{r+1}+x^r+1=0$ and $x^{r+1}+x+1=0$ each have $r+1$ simple roots (differentiate), none in the excluded orbit. Remove the $e$ fixed points and divide by 3. Each remaining orbit gives a parameter in $\mathbb F_r$. CRT makes the two local choices independent; the two nonzero translations are equiprobable, and the required mixed event has probability bounded below by an absolute constant.

**Converting a target or a masked sum back to a random scalar.** In any oriented cyclic cubic $A/R$, choose a uniform trace-zero $b$, for example $b=w-\sigma w$ for uniform $w\in A$. The map onto trace zero is surjective: its kernel is the scalars and trace is onto, since 3 is invertible. Reject nonunits $b$, put $x=b/\sigma b$, and require $t=\operatorname{Tr}x$ to have unit $t^2+3t+9$. Then $\sigma x=-1/(1+x)$ because $b+\sigma b+\sigma^2b=0$. The element $x$ gives an oriented isomorphism $R[X]/f_t\simeq A$: its three conjugates are the three distinct roots on every geometric fiber. Use **only $t$** in testing the public presentation.

Conversely each unramified parameter of the same local translation type gives exactly three oriented identifications at $r$, by choosing the image of $X$. Each resulting $x$ has $r-1$ preimages $b$ in the trace-zero plane: $b/\sigma b=x$ is solvable on units because $\operatorname{Norm}x=1$ (the ratio map has kernel the scalars and its image has the size of the norm-one group); any solution has trace zero by the displayed equation for $\sigma x$. These preimage counts are exact, both at an inert and at a split prime. They show the accepted $t$ is **uniform among all parameters of the input's type**; rejection has constant expected cost at $p,q>7$. This holds on each call, even when $A$ was assembled by tensoring many previously selected torsors. Applying the harvesting and masking proof with this re-encoding gives the stated average-to-worst-case simulation. No Chebotarev estimate enters. [Exact type counts, re-encoding multiplicities and composite gcd control](../checks/shanks_cubic_readouts.py).
