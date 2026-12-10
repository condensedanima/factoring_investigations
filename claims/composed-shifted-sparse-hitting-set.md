---
id: composed-shifted-sparse-hitting-set
title: A degree-independent deterministic black-box identity test for the difference of two shifted sparse real polynomials
kind: theorem
status: proved
quantifier: "all numbers of variables and sparsities; arbitrary nonnegative integer exponents and real coefficients and translations"
assumes: []
depends_on: []
superseded_by: null
tags: [black-box-PIT, sparse-polynomials, Wronskian, hitting-sets]
---

Let the **only** oracle evaluate $H(X)=f(X+a)-g(X+b)$, where $f,g\in\mathbb R[X_1,\ldots,X_n]$ have at most $s,t\ge1$ terms. Neither sparse input, shift, degree bound, nor derivative is supplied. There is an explicit integer hitting set of size polynomial in $n,s,t$, **independent of all exponents**. This is deterministic black-box PIT in the composed-oracle model asked for over $\mathbb Q$ in [Bläser–Dutta–Dutta–Jindal, §5](../papers/sparse-set-blaser-dutta-dutta-jindal.pdf). It needs only the oracle's zero versus nonzero answer. The bit cost of constructing the points is polynomial; no polynomial bound is asserted for the output length or bit cost of an exact real/rational oracle evaluation. This is not general circuit PIT. In particular the proof groups the terms at two shared translations and uses real, not arbitrary complex, shifts.

**Only the first noncanceling homogeneous layer is needed.** Suppose $H\ne0$ has total degree $k$. Write $c=a-b$. Its leading homogeneous part is unchanged by translating back by $b$: it equals that of $f(X+c)-g(X)$. Those last two polynomials agree in all degrees $\ge k+1$. By [Bläser et al., Lemma 3.2](../papers/sparse-set-blaser-dutta-dutta-jindal.pdf#page=15), each monomial $X^\alpha$ of $f$ of degree $>k$ contributes at most $st$ terms in that upper truncation after shifting **individually** by $c$. Their truncated isolation proof (binomial expansion and Euler operators on integer exponent vectors) holds over $\mathbb R$. Any degree-$k$ term of this shifted monomial descends by one exponent step from a degree-$(k+1)$ term of the same monomial: some shifted coordinate with $c_i\ne0$ still has an unused power, and no binomial coefficient vanishes. Consequently it contributes at most $n st$ monomials of degree $k$. A monomial originally of degree $k$ contributes just one; lower degrees contribute none. With $g$ included, $H_k$ has sparsity at most $U=s(nst+1)+t$. If a summand is zero or the upper truncation is empty the bound holds directly. The hypothesis of Lemma 3.2 when there are uncanceled larger input degrees is met: translation preserves total degree, so both summands have the same degree there.

**Directions.** Take distinct positive primes $p_1,\ldots,p_n$ and $v_j=(p_1^j,\ldots,p_n^j)$ for $0\le j<U$. A monomial $X^\alpha$ takes the value $(\prod p_i^{\alpha_i})^j$. Unique factorization and the ordinary Vandermonde determinant imply that some $H_k(v_j)\ne0$. Thus some radial restriction $H(zv_j)$ is a nonzero polynomial. This step still works after arbitrarily many top layers have canceled; the algorithm does not have to know $k$ or which direction works.

**Distance along each ray.** The univariate restriction is a sum of $h=s+t$ or fewer real-coefficient products of nonnegative integer powers of at most $m=2n$ fixed real linear polynomials, namely $(v_j)_i z+a_i$ and $(v_j)_i z+b_i$. [Koiran, Portier and Tavenas, Theorem 13 and Corollary 18](https://arxiv.org/abs/1205.1015) bound the number of distinct real roots of any nonzero such polynomial by $h^3m/3+2hm+h$ (their factor-degree parameter is one). Hence the points
\[
\{zv_j:\;0\le j<U,\quad 1\le z\le 1+\lceil h^3(2n)/3\rceil+4hn+h\}
\]
hit $H$. Their coordinates have $O(U\log(2n)+\log(2nh))$ bits using the first $n$ primes. The univariate Wronskian theorem by itself cannot ensure a nonzero line restriction; the upper-truncation lemma by itself cannot detect the leading coefficient from an oracle with exponentially large degree. The two estimates remove these separate obstacles.

[Executable hitting set and coefficient-layer controls](../checks/composed_sparse_hitting.py). The theorem is independent of [[sparse-shifts-all-finite-fields]] and supplies no factorization of an integer.
