---
id: balanced-rough-four-neighbor-factoring
title: Many balanced semiprimes with four rough neighboring orders factor deterministically in polynomial time
kind: theorem
status: audited
quantifier: "each fixed b>=1, 0<theta<1/(4b), and all sufficiently large X; at least c_(b,theta) X/log X distinct semiprimes"
assumes: []
depends_on: []
superseded_by: null
tags: [deterministic-factoring, balanced-semiprimes, shifted-primes, Bombieri-Vinogradov, computational-families]
---

There is one deterministic polynomial-time algorithm, taking **only $N$**, with this property. Fix an integer $b\ge1$ and $0<\theta<1/(4b)$. For every sufficiently large $X$, it splits $\gg_{b,\theta} X/\log X$ distinct $N=pq$ with $X<p<q\le9X/8$, for which **each** of $p-1,p+1,q-1,q+1$ has at least $b$ distinct prime divisors exceeding $X^\theta$. Moreover $q-p\gg X/[(\log X)(\log\log X)^2]$. The large primes shared by the minus neighbors need not be supplied. This is a lower count, not a positive proportion of all balanced semiprimes.

**Algorithm.** Put $n=\lceil\log_2 N\rceil$, $B=n\lceil\log_2(n+2)\rceil^2$. For $1\le u<v\le B$ test if

$$D=(u-v)^2+4uvN$$

is square. When it is, try $d=(\sqrt D-u-v)/(2uv)$, accepting only if positive integral and $(du+1)(dv+1)=N$. Return the two proper factors. Otherwise finish the list without a split. All operations are on $O(n+\log B)$ bits, using $O(B^2)$ integer square tests and polynomial bit time. The identity for $p=du+1,q=dv+1$ is $D=(2duv+u+v)^2$. This is a bounded-ratio generalized Fermat search; the algorithmic mechanism is classical. What needs proof is the unconditional number of balanced inputs on which it succeeds **simultaneously with the four roughness and gap conditions**.

**Count marked primes before pairing.** Write $I=(X,9X/8]$, $A=\lceil(\log X)(\log\log X)^2\rceil$, and choose $\theta<\eta<1/(4b)$. Take a prime $u\in[A,2A]$ and choose $2b$ distinct primes in $(X^\theta,X^\eta]$, denoting the first set of $b$ by $R$ and the others by $S$. Count primes $p\in I$ satisfying

$$p\equiv1\pmod{u\prod_{r\in R} r},\qquad p\equiv-1\pmod{\prod_{s\in S}s}.$$

For each choice this is one reduced class. Each modulus occurs $O_b(1)$ times since only the small prime can be $u$. The moduli are $\le2A X^{2b\eta}<X^{1/2-\delta}$ for some fixed $\delta>0$. [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv), at both endpoints, gives total $\Lambda$-weighted count $\gg X/\log A$: the reciprocal $\varphi$ weights of $u$ sum to $\asymp1/\log A$ by the prime number theorem, those of each of the $2b$ large primes sum to $\log(\eta/\theta)+o(1)$ by Mertens, and diagonal choices of these primes have $o(1)$ relative weight. The total mean-error is $O_M(X/\log^M X)$ for fixed $M$. Prime powers with exponent at least two cost $O(X^{1-\delta}\log^2 X)$ even allowing $O(\sqrt X\log^2 X)$ per modulus. Divide by $O(\log X)$ and discard the marks: each fixed $(p,u)$ occurs $O_{b,\theta}(1)$ times, since each neighbor has at most $O_\theta(1)$ prime divisors $\ge X^\theta$. We obtain $M\gg X/(\log X\log A)$ distinct incidences $(p,u)$.

**Pair in a common bucket.** Put each incidence into bucket $d=(p-1)/u$. There are $O(X/A)$ buckets. The mean occupancy among these possible buckets tends to infinity since $A/(\log X\log A)\to\infty$. Cauchy–Schwarz, subtracting the $M$ diagonal pairs, gives $\gg M^2 A/X\gg X A/[(\log X)^2(\log A)^2]\gg X/\log X$ unordered pairs. Within a bucket distinct incidences have distinct primes $u,v$ and distinct $p,q$. Their gcd relation is exact: $d=\gcd(p-1,q-1)$ since $u,v$ are distinct primes. Thus the same $N$ cannot be counted from different buckets. Every large mark dividing $p-1$ actually divides $d$ since it exceeds $2A$. The plus-neighbor marks may be different at $p,q$; indeed $\gcd(p+1,q+1)\mid2(v-u)$. Finally $q-p=d(v-u)\ge d\gg X/A$, and $B\ge2A$ for all large $X$ since $n\ge2\log_2 X$. This proves all conclusions with no hypothesis about primes taken by two fixed linear forms at once.

**Relation to order searches.** On these inputs $\gcd(N-1,p-1)=\gcd(N-1,q-1)=d$. For a random unit $g$, the two orders of $g^{N-1}$ are $1$ or $u$ and $1$ or $v$, respectively. Both are 1 only with probability $1/(uv)$. Test the initial gcd, then a [local residual-order product tree](one-local-residual-order.md) up to $2A$ (or a comparable public bound). With both orders nontrivial the local orders are the distinct primes $u,v$ and no global order appears through $O(A)$, so the tree splits. This uses about $\sqrt A$ baby/giant residues after the one exponentiation, apart from logarithmic factors. The deterministic count and algorithm do not rely on this optional randomized refinement. [Finite checks of the factoring identities and incidence bookkeeping](../checks/balanced_order_buckets.py).