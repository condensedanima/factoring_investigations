---
id: dyadic-midpoint-rough-semiprimes
title: A counted shared-suffix factoring class outside ordinary near-square windows
kind: theorem
status: proved
quantifier: "all large X; fixed b>=1, 0<theta<1/(4b), e>=0 integral, 0<kappa<1/2 and 0<tau<1 with 3 kappa + 2 tau < 2"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, dyadic-congruences, semiprimes, Bombieri-Vinogradov, Fermat]
---

There is a deterministic algorithm taking only $N$, using $O_e((\log N)^{2e})$ integer square tests and polynomial bit time, that splits

$$\gg_{b,\theta,e} X^{3/2}(\log X)^{e-2}$$

distinct balanced Blum semiprimes $N=pq$, $X<p<q\le9X/8$. We can simultaneously require $q-p\ge\delta X$ for some fixed $\delta>0$, at least $b$ distinct prime factors $>X^\theta$ in **each** of $p-1,p+1,q-1,q+1$, and **no** integers $x,y,k$ with

$$1\le k\le X^\kappa,\qquad |x-\sqrt{kN}|\le X^\tau,\qquad x^2-kN=y^2.$$

In particular a square window and multiplier range both of size $X^\eta$ can be excluded for every fixed $\eta<2/5$. This concerns a single square hit, not a dependency involving several rows. The count is not a positive fraction of all balanced inputs.

**The four-candidate case.** Write $n=\operatorname{bitlength}(N)$, $t=2^{\max(1,\lceil n/4\rceil-e\lfloor\log_2 n\rfloor)}$. Compute the roots of $N$ modulo $t^2$ by lifting each successful residue one bit at a time, with at most four surviving at any level for odd $N$. For each such residue test representatives $\sqrt N<m\le2\sqrt N$ for which $(m^2-N)/t^2$ is an integer square $y^2$; verify the candidate factors $m\pm ty$. If $2t\mid q-p$, the midpoint $(p+q)/2$ works. The number of candidates is $O(1+\sqrt N/t^2)=O_e(n^{2e})$. For $e=0$, $t^2>\sqrt N$, so at most **four** square tests are needed after the lifts. The public congruence method for long shared suffixes is known: [Bahig–Nassr–Bhery, Corollary 1 and its proof, pp. 247–248](https://doi.org/10.18576/amis/110130), crediting Steinfeld–Zheng. The point here is the count with simultaneous conditions, not the invention of shared-bit factoring.

**Primes to pair.** Choose $\theta<\alpha<1/(4b)$. Mark $b$ different primes in $(X^\theta,X^\alpha]$ on each of $p-1,p+1$, all $2b$ distinct, and require $p\equiv3\bmod4$. Each tuple specifies a reduced residue class modulo $4\prod\ell<X^{1/2-\epsilon}$ for fixed $\epsilon>0$ and large $X$; a modulus is used at most $(2b)!$ times. [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) at both ends of the prime window bounds the total von Mangoldt error by $O_{b,H}(X/\log^H X)$ for each fixed $H$. The sum of reciprocal totients is bounded below by a positive constant: $\sum_{X^\theta<\ell\le X^\alpha}1/(\ell-1)\to\log(\alpha/\theta)$ and repeated marks cost $o(1)$. Each integer admits $O_{b,\theta}(1)$ tuples because either neighbor has only $O_\theta(1)$ prime factors above $X^\theta$. Higher prime powers have total weight $O(\sqrt X\log^2X)$ before this bounded multiplicity. We obtain $S\gg_{b,\theta}X/\log X$ distinct marked primes. Compare [[balanced-rough-four-neighbor-factoring]] for another pairing of marked primes.

Take $A$ to be twice the largest $t$ for the bit lengths in this window of products, so every $2t(N)$ divides $A$ and $A\asymp_e\sqrt X/(\log X)^e$. Cauchy–Schwarz over residue classes modulo $A$ gives at least $(S^2/A-S)/2\gg X^2/(A\log^2X)$ unordered pairs. No equidistribution modulo $A$ is assumed. For each possible $p$, the Brun–Titchmarsh interval bound gives $O(\delta X/[A\log X])$ partners within $\delta X$ in its class when $\delta>0$ is fixed and $X$ sufficiently large: $\varphi(A)=A/2$ and $\log(\delta X/A)\asymp\log X$. Summing over $O(X/\log X)$ choices of $p$ and then choosing $\delta$ small leaves the asserted count, with distinct products.

**Deleting the near-square hits.** Write $K=X^\kappa$, $W=X^\tau$. At a hit, $0\le y\ll X^{(1+\tau)/2} k^{1/4}$ after replacing $y$ by $|y|$, so $x-y,x+y\asymp X\sqrt k$ uniformly since $\tau<1$. Both positive factors are smaller than $pq$ and $k<p,q$; one contains $p$, the other $q$. Thus for some $uv=k$ we have $|up-vq|\ll X^{(1+\tau)/2}(uv)^{1/4}$. Importantly **both** $u$ and $v$ are comparable to $\sqrt k$. Group them dyadically as $u,v\asymp U\ll\sqrt K$. For each $p,u,v$, the possible $q$ lie in an interval of length $O(X^{(1+\tau)/2}/\sqrt U)$ in the single residue class $p\bmod A$. At this scale there are $O(U^2)$ pairs $(u,v)$. Summing the geometric bounds and allowing $O(X)$ starts $p$ excludes at most

$$O\big(X K + X^{1+\tau/2} K^{3/4}(\log X)^e\big).$$

Both terms are lower order than the count by $\kappa<1/2$ and $3\kappa+2\tau<2$. The estimate imposes no independence between the excluded windows and the shared suffix.

[Original construction and examples](../log/2026-12-04-adaptive-regev-construction.md#a-counted-family-including-a-separation-from-ordinary-windows); [standalone dyadic midpoint checker](../checks/adaptive_regev_construction.py). The original $2/7$ cutoff discarded the denominator $v$ when bounding the length of the interval for $q$. The stronger $2/5$ cutoff above is a count, not an asymptotic improvement for unrestricted factoring.

[Small matched-input and slack checks](../checks/crt_orientation_density.py). These verify the public midpoint arithmetic, not the asymptotic count.