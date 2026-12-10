# Squares and collisions on the crossed branch

Reverse $h$ on $b$ in the [selectable row](2026-12-07-selectable-reciprocal-rows.md), keep $m+2$ on $c/S$, and negate $m+2$ at the selected subset $F$. On this branch **every positive square label splits $N$**, unless a gcd has split it already. A repeated signed label on two different normalized vectors in the same field also splits $N$ (vectors differing by global sign count as the same). Neither supplies an input-only splitter on its own: over $X<p,q\le2X$, only $X^{13/8+o(1)}$ ordered prime pairs admit a square anywhere on this branch, allowing every seeded word and shift. Only $X^{7/4+o(1)}$ pairs admit a useful exact collision or a factor from a label gcd. The bounds are for the stated parameters, not for arbitrary large-block constructions.

## The small rational lift

Put $\theta^2=D$, $R=(r,u+\theta)$, $P_\ell=(\ell,1+\theta)$, $d_F=r\prod_{\ell\in F}\ell$, and $d_*=rS$. The scalar and the slope ideal on the crossed branch are

$$\lambda=\frac{(r+km+k\theta)(m+2+\theta)}r,\qquad I_F=(\lambda)\frac{K_F^2}{(d_F)},\quad K_F=\bar R\prod_{\ell\in F}\bar P_\ell.$$

This follows by conjugating only the $b$-ideal in the [ideal formula for the original branch](2026-12-07-seeded-gauss-minimum-rigidity.md). In particular $\operatorname{Nm}\lambda=M$, $\rho(\lambda)=z$, and for a minimum $\beta$ we know the normalized field element

$$\xi=\beta/\lambda=(A+B\theta)/d_*,\qquad A,B\in\mathbb Z,\quad e=\operatorname{Nm}\xi,\quad w=\rho(\xi)=A/d_*\pmod N.$$

The same denominator $d_*$ works for every word. Write $\Delta=m-\sqrt D$. The embeddings $\lambda_+,\lambda_-$ are positive and have sizes $\asymp D,\asymp\Delta^2$, respectively: their factors are $1+(k/r)(m\pm\sqrt D)$ and $m+2\pm\sqrt D$. Thus $\sqrt M\asymp\sqrt D\,\Delta$. Gauss's bound gives $|\beta_\pm|\ll\sqrt M D^{1/4}$, so

$$|\xi_+|\ll \Delta D^{-1/4},\qquad |\xi_-|\ll D^{3/4}/\Delta.$$

To state uniform height bounds let $X$ be comparable to $\sqrt N$ (the estimates do not require a balanced factorization). Then $S,\mu=X^{o(1)}$, $d_*=X^{1/8+o(1)}$, $\Delta\gg X^{1/4}$, and $\Delta\le X^{5/16+o(1)}$. It follows that

$$|A|\le X^{11/8+o(1)},\qquad |B|\le X^{3/8+o(1)},\qquad |A+B\sqrt D|\le X^{-1/16+o(1)}.\tag{1}$$

In particular $|\xi_+|<1<|\xi_-|$ eventually: $|e|$ is a nonzero integer. This also excludes $B=0$.

Suppose $e=t^2>0$. If $e$ is a unit and $w\equiv\pm t\pmod N$, then $A\equiv\pm d_*t\pmod N$. Now $d_*t\le X^{5/8+o(1)}$ and $|A|+d_*t<N$, so $A=\pm d_*t$. The norm equation implies $B=0$, a contradiction. The gcd with $w-t$ therefore splits the odd input; a nonunit $e$ already did so. For two equal signed unit labels, global root agreement likewise implies $A_1=\pm A_2$ exactly by (1). Equality of the field norms gives $\xi_1=\pm\xi_2$ or $\pm\bar\xi_2$. The conjugate is impossible by $|\xi_+|<1<|\xi_-|$. For different words $F,G$ yielding the very same $\xi$ up to sign, each $\ell\in F\mathbin\triangle G$ divides $e$: at one split prime above $\ell$ one normalized ideal requires valuation at least one, and the unflipped ideal requires integrality at both primes.

## Counting the opportunities on balanced inputs

Take distinct odd primes $X<p,q\le2X$ with $N=pq$. All exponents below allow the full range of $\mu\le6S=X^{o(1)}$, all admissible $m,k$, every word and every tied minimum.

For a square, assign $p,q$ to the opposite signs, since the root is mixed. There are nonzero signed integers $i,j$ with

$$A-d_*t=ip,\qquad A+d_*t=jq,\qquad ij=\mu B^2.$$

The alternatives interchange $p,q$. By (1), $|A|=\sqrt D\,|B|+o(1)$, whereas $d_*t=o(X)$, so $|i|,|j|\asymp\sqrt\mu\,|B|$. Fix $p,\mu,|B|$. There are $X^{o(1)}$ divisor pairs $i,j$ since $|\mu B^2|\le X^{3/4+o(1)}$. The inequality $|jq-ip|\le X^{5/8+o(1)}$ gives $O(1+X^{5/8+o(1)}/|B|)$ choices of $q$ for each. Sum over $1\le|B|\le X^{3/8+o(1)}$, over $\mu=X^{o(1)}$ possibilities and over $p$ to get $X^{13/8+o(1)}$ ordered pairs.

For a useful exact collision, one of $C=A_1\pm A_2$ is nonzero and divisible by an original prime, say $p$. With the same sign put $B'=B_1\pm B_2$. A label gcd has the identical description with $C=A_1$, $B'=B_1$ since $d_*$ is a unit. In both cases $C=ip$ with $i\ne0$ and

$$0<|B'|\le X^{3/8+o(1)},\qquad |ip+B'\sqrt{\mu pq}|\ll X^{-1/16+o(1)}.\tag{2}$$

If $B'=0$ the error bound contradicts $|C|\ge p$. For fixed $p,\mu,B'$, we have $|i|\ll\sqrt\mu\,|B'|$. For each such $i$ the interval (2) contains at most one integer $q$ for large $X$: the derivative in $q$ has magnitude $\asymp\sqrt\mu\,|B'|$ on $[X,2X]$. Summing $O(X^{o(1)}|B'|)$ up to $X^{3/8+o(1)}$ and then over $\mu,p$ gives $X^{7/4+o(1)}$ ordered pairs. This argument also allows comparisons of two *unequal* labels whose rational-square ratio has numerator and denominator bounded by any fixed polynomial in $\log N$: multiply $A_i,B_i$ by the corresponding integer square-root multipliers before (2). The bounds only acquire $X^{o(1)}$ factors. It even holds for the gcd of any explicitly weighted sum of the lifts on this branch if the sum of the absolute integer weights is $X^{o(1)}$ and the lifted sum is nonzero.

There are $\asymp X^2/(\log X)^2$ balanced ordered pairs. These obstructions do not use the number of words tested; they count all possible witnesses satisfying (1). The bounds do not cover unrestricted rational-square ratios, multiplicative class relations, or other archimedean ranges. For the elementary multiplicative relations obtained by cancelling the exponents of $R,P_\ell$, the normalized elements themselves give the principal generator, with exactly the product of their stored residues. A different norm-one unit or a relation having different ramified parities at the input primes would be extra data.

## Changing the multiplier, or repeating the coideal

The two-row collision count extends to different $\mu_1,\mu_2=X^{o(1)}$ satisfying the row hypotheses. Clear both normalized elements by the common denominator $r\,\operatorname{lcm}(S_1,S_2)=X^{1/8+o(1)}$, so each $A_i,B_i$ still satisfies (1), with $D_i=\mu_i N$. If two equal signed labels have different roots up to global sign, write $A_1-A_2=ip$ and $A_1+A_2=jq$, interchanging $p,q$ if necessary. Both integers are nonzero and

$$ij=\mu_1 B_1^2-\mu_2 B_2^2,\qquad \big|ip+(B_1\sqrt{\mu_1}-B_2\sqrt{\mu_2})\sqrt{pq}\big|\le X^{-1/16+o(1)}.$$

Given $\mu_1,\mu_2,B_1,B_2$, the nonzero right side of the first equality has $X^{o(1)}$ divisors. In the second inequality the coefficient of $\sqrt{pq}$ has magnitude $\asymp |i|\gg1$ on a solution, so at most one $q$ works for each $p,i$. Summing over the $X^{3/4+o(1)}$ choices of $B_1,B_2$ gives the same $X^{7/4+o(1)}$ count. If $\mu_1/\mu_2$ is not a rational square, *any* equal signed unit label is useful: global agreement would imply $A_1=\pm A_2$, hence $\mu_1 B_1^2=\mu_2 B_2^2$ with both $B_i\ne0$. Multipliers of size $(\log N)^{O(1)}$ on the two elements again change only the $o(1)$ exponents.

For a fixed field and fixed $F$, the explicit crossed vector $d_F\lambda$ has exactly the coideal

$$ (d_F\lambda)I_F^{-1}=\bar K_F^2=R^2\prod_{\ell\in F} P_\ell^2.$$

This identity is independent of $m,k$, including at nonmaximal orders. Its rational root after removing the mask is $d_F$ exactly. For an actual minimum $\beta_i$ put $J_i=(\beta_i)I_i^{-1}=(\xi_i)\bar K_i/K_i$. Then for any integer exponents $a_i$,

$$\prod J_i^{a_i}=(g)\bar A/A,\qquad g=\prod\xi_i^{a_i},\quad A=\prod K_i^{a_i},\quad \rho(g)=\prod w_i^{a_i}\pmod N$$

on unit labels. If the seed exponents cancel, $\bar A/A=O$. If $A=(\eta)$ is made principal explicitly, $g\bar\eta/\eta$ is a generator giving the same residue: $\eta$ is a unit at $N$ since $A$ is supported only at $3S$. A different generator may contribute a norm-one unit, or an independently supplied generator of $\bar A/A$ with $[A]$ of order two may have nonconstant ramified parity at the input primes. Neither comes from the repeated planted coideal.
