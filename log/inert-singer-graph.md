# The inert multiplier on the three-term graph

Let $p,q>3$ be distinct primes, $K=\mathbb F_{q^3}$, $h=q^2+q+1$, and $H=\ker(\operatorname{Nm}_{K/\mathbb F_q})$. At the inert prime the two input laws give the same uniform $u\in H$. For orientation $j=1,2$, set $e=pq-q^j$ and $F_e(u)=1+u+u^e$. Write $\mu_e=h^{-1}\sum_H\chi_K(F_e(u))$, with $\chi_K(0)=0$. This is the mean of the local norm sign since $\chi_K=\chi_q\circ\operatorname{Nm}$. The unit-conditioned multiplier is $\mu_e/(1-|Z_e|/h)$, where $Z_e=\{u:F_e(u)=0\}$.

For balanced $p,q\in(X,2X]$, $|Z_e|/h=O(q^{-3/2})$ on **every** pair. On all but $X^{-1/2+o(1)}$ of the pairs both orientations have $Z_e=\varnothing$. There the unit-conditioned and raw multipliers agree, and neither is exactly zero: the numerator is a sum of an odd number of signs. A short rational approximation to $p/q$ gives a power saving on the multiplier itself, as proved below. It does not cover typical balanced pairs.

## Exact zero locus

Put $D=\{u\in H:1+u+u^{q+1}=0\}$ and let $H_g$ denote the subgroup of order $g\mid h$. Then

$$
 Z_e=(D\cap H_{\gcd(h,e+q^2)})\ \cup\ (D^{-1}\cap H_{\gcd(h,e+q)}).
$$

In fact, if $1+u+v=0$ with $u,v\in H$, then $\operatorname{Nm}(1+u)=-1$. Set $x=u$, $y=u^q$; the third conjugate is $1/(xy)$. The identity

$$
 xy(\operatorname{Nm}(1+u)+1)=(1+x+xy)(1+y+xy)
$$

says either $1+u+u^{q+1}=0$ or $1+u+u^{-q}=0$. In each case $v$ is forced. Substituting $v=u^e$ proves both inclusions, since $q+1\equiv-q^2\pmod h$ and the second curve is $D^{-1}$.

Under $[w]\mapsto w^{q-1}$, $K^\times/\mathbb F_q^\times\simeq H$, and $D$ is the projective line $\operatorname{Tr}(w)=0$. For $c\ne1$ in $H$, this line and its translate by $c$ meet in one projective point. They are distinct: multiplication by a nonscalar in $K$ has irreducible minimal polynomial of degree three, so cannot preserve a plane over $\mathbb F_q$. Thus $D$ has $q+1$ elements and each $c\ne1$ occurs once as an ordered ratio of two elements of $D$. If $n=|D\cap H_g|$ then $n(n-1)\le g-1$, also for $D^{-1}$.

In the two orientations the subgroup orders in the displayed formula are respectively

$$
 (\gcd(h,p+q-1),\gcd(h,p)),\qquad (\gcd(h,p),\gcd(h,p-q+1)).
$$

The last argument is never zero for odd $p,q$. All four orders are $O(q)$ on balanced pairs. The ratio count therefore bounds $|Z_e|$ by $O(\sqrt q)$, not just by the sizes of the two lines.

## How many balanced pairs have any inert zero?

A zero of exact order $d$ has $d\mid h$ and $d$ divides one of $p,p+q-1,p-q+1$. Here $d=1$ is impossible. If $d=3$ then $q\equiv1\pmod3$ and $e\equiv p-1\not\equiv2\pmod3$, so $1+u+u^e\ne0$ at either primitive cube root. For $d>3$, some $a\equiv q+1$ or $-q\pmod d$, chosen in $[0,d)$, satisfies

$$
 q\mid R_{d,a}:=\operatorname{Res}(\Phi_d(T),1+T+T^a),\qquad 0<|R_{d,a}|\le3^{\varphi(d)}.
$$

The divisibility follows from the common root $u$ in characteristic $q$, with $q\nmid d$. Over $\mathbb C$, three unit complex numbers $1,z,w$ can sum to zero only if $z,w$ are the two primitive cube roots. This rules out a common complex root for $d>3$, and the product formula gives the stated upper bound. For example, all candidate subgroup orders $<\log q/\log 3$ suffice for a deterministic zero-free certificate.

For fixed $d$, at most $2^{\omega(d)}$ residues $q\bmod d$ satisfy $q^2+q+1\equiv0$. Away from 3 the roots are simple; at 3 there is one root and none modulo 9. Accordingly there are at most $2^{1+\omega(d)}$ choices of $a$. Each nonzero resultant accounts for $O(d/\log X)$ prime divisors $q\in(X,2X]$. For each such $q$ one of three congruences on $p\bmod d$ must hold, giving $O(X/d+1)$ integer partners. Summing over $3<d\le\sqrt X$ counts at most $X^{3/2+o(1)}$ pairs. For larger $d$, fix $q$ first: $h$ has $X^{o(1)}$ divisors, and each $d>\sqrt X$ allows $O(\sqrt X)$ partners. This gives the same bound. Dividing by the number of ordered window-prime pairs proves the exception fraction $X^{-1/2+o(1)}$. This estimate concerns exact zeros, not cancellation of signs on the units.

## A short-slope bound for the actual multiplier

Choose integers $k\ge1,m$, put $b=kp-mq$ and $L=1+k+|m|+|b|$. For both orientations, uniformly in these integers and for $q>7$,

$$
 |\mu_e|,\quad |\mathbb E[\chi_K(F_e(u))\mid F_e(u)\ne0]|\ \ll\ L/\sqrt q+L^2/q.
$$

The bound on the conditional mean holds in particular on balanced pairs. In general $|Z_e|\le2(q+1)$ already suffices. We need only treat $L\ll\sqrt q$ since otherwise the trivial estimate applies. To see why the large exponent disappears, put

$$
 a=m-k\,\mathbf1_{j=2},\qquad B=b-k\,\mathbf1_{j=1}-a.
$$

Then $ke\equiv-a+Bq\pmod h$. Write a uniform element of each coset of $H^k$ as $u=cw^k$ for uniform $w\in H$. In geometric torus coordinates $x=w$, $y=w^q$ on the rational points (the third coordinate is $(xy)^{-1}$), the first component of the readout is

$$
 G(x,y)=1+c x^k+c^e x^{-a}y^B.
$$

If $B\ne0$, invert $y$ if necessary. After dividing by the leading monomial, consider the equation in $y$ over $\overline{\mathbb F}_q(x)$. At a root of $1+c x^k$ its constant coefficient has valuation exactly one since $q\nmid k$. Eisenstein gives an irreducible Laurent factor of multiplicity one; indeed $G$ itself is irreducible up to a unit. Its two geometric Frobenius conjugates are either associates of it or both distinct from it, since the three factors form a cycle. The norm product has an odd divisor in either case.

For $B=0$ each conjugate is univariate along a different torus character, $x$, $y$, or $(xy)^{-1}$, so they share no divisors. It suffices to show $G(x)$ has an odd nonzero root. When two exponents coincide their coefficients cannot cancel: $1,c,c^e$ belong to the odd-order group $H$ and $-1\notin H$. The remaining binomial has simple roots since its width is $<q$. If all exponents are distinct, remove the lowest power and write $A+C x^r+D x^s$ with $0<r<s<q$. A multiple root must satisfy both $x^r=-As/(C(s-r))$ and $x^s=Ar/(D(s-r))$. There are at most $\gcd(r,s)$ such roots, with multiplicity exactly two by the derivative. For every root to be even would require $s=2r$ and $C^2=4AD$. But $C^2/(AD)\in H$, whereas $\operatorname{Nm}(4)=64\not\equiv1\pmod q$ for $q>7$.

Now parametrize $w=v/v^q$ with $v\in K^\times$. This map has constant fibers and fixed rational degree in three $\mathbb F_q$ coordinates. Geometrically it is two successive coordinate ratios with a free scalar, so the odd divisor survives the substitution. In this parametrization the norm product, after clearing the denominator by a square, has degree $O(L)$; $v^q$ here is the linear Frobenius map on the three coordinates. The [random-line Weil argument](../claims/joint-jacobi-factor-or-indistinguishability.md) applies: in characteristic above the degree, the squarefree part stays separable and of full degree outside $O(L^2/q)$ of affine lines by the discriminant. On each good line quadratic Weil gives $O(L/\sqrt q)$ for the normalized sum, including the cost of zeros of square factors. Omitting denominators costs $O(L/q)$. The bound is uniform in the coset, with no coprimality restriction on $k$ and $h$.

For example $k=m=1$ gives $O(q^{-\delta})$ when $|p-q|\le q^{1/2-\delta}$, for $0<\delta<1/2$. More generally the same saving holds whenever $L=O(q^{1/2-\delta})$. For each fixed $q$ only $O(Y^2)$ integers $p$ in a balanced window can have $L\le Y$: for each $k\le Y$ there are $O(k)$ possible $m$, each allowing $O(1+Y/k)$ partners. Thus no positive-density conclusion for the fixed coefficient $1$ follows by requesting a power saving from this certificate.

## Randomizing one coefficient is a different experiment

For comparison let $c$ be uniform in the full cubic algebra at the inert prime and set $\mu(c)=\mathbb E_{u\in H}\chi_K(1+u+c u^e)$. With $b_u=(1+u)/u^e$, the character equals $\chi_K(c+b_u)$ since $H$ consists of squares. The two-translate quadratic-character identity gives exactly

$$
 \mathbb E_c\mu(c)^2=\Pr_{u,v\in H}(b_u=b_v)-q^{-3}\le3q/h.
$$

Indeed $\operatorname{Nm}(b_u)=\operatorname{Nm}(1+u)=2+s+t$, where $s=\operatorname{Tr}(u)$, $t=\operatorname{Tr}(u^{-1})$. Fixing the norm and $s$ fixes $t$, and $u$ must be a root of $T^3-sT^2+tT-1$. This gives at most $3q$ preimages, irrespective of $e$. The two-translate identity has normalized value $1-q^{-3}$ at equal shifts and $-q^{-3}$ otherwise, by the substitution $z=(c+b_u)/(c+b_v)$ off the pole. This rules out a large multiplier for most random cubic coefficients even when the slope certificate says nothing. It gives no bound at the designated coefficient $c=1$.

[Finite-field fixture](../checks/inert_singer_graph.py): exact zero loci for every exponent in small Singer groups, both coset-reduced sign laws, and the random-coefficient second-moment identity.
