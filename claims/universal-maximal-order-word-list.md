---
id: universal-maximal-order-word-list
title: A deterministic polynomial list of words attains the full exponent of any generated finite abelian group
kind: theorem
status: proved
quantifier: "all k,b >= 1 and all k-generator finite abelian groups of exponent at most 2^b"
assumes: []
depends_on: []
superseded_by: null
tags: [abelian-groups, derandomization, hitting-sets, group-exponent, order-finding]
---

Given just $k,b$, one can construct in deterministic $\mathrm{poly}(k,b)$ time a family of nonnegative exponent vectors $e\in\mathbb Z^k$, of polynomial cardinality and bit length, with the following universal property. For any list of generators $g_1,\dots,g_k$ of a finite abelian group $H$ with exponent $E\le 2^b$, at least one word $\prod_j g_j^{e_j}$ has order **exactly $E$**. The family does not know, test, factor, or even output $E$; nor does it identify a successful word. The same list works for every quotient of $H$, with possibly different successful words. The input bound on $E$ is a size bound, not a supplied multiple.

**Prime constraints used only in the proof.** For each prime $\ell\mid E$, the invariant factors furnish a surjection $H\to\mathbb Z/\ell^{v_\ell(E)}$. The images of the generators reduced modulo $\ell$ give a nonzero vector $a_\ell\in\mathbb F_\ell^k$. The sufficient condition $a_\ell\cdot e\ne0$ ensures the word retains the entire $\ell$-power. There are at most $b$ such primes. We construct the words without any of these linear forms.

**Small primes.** Let $L=2kb+2$. For each prime $\ell\le L$ let $Q_\ell=\ell^d$ be the least such power at least $8kL^2$, so $Q_\ell<8kL^3$. Represent $\mathbb F_{Q_\ell}$ in a polynomial basis. This is deterministic polynomial work here: enumerate the at most $Q_\ell$ monic polynomials of degree $d$ and test irreducibility by polynomial gcds (even enumeration of possible proper factors suffices at this field size). Construct a local alphabet as follows. A uniform pair $A,B\in\mathbb F_{Q_\ell}$ determines the vector whose $j$-th component is the dot product over $\mathbb F_\ell$ of the basis coefficients of $B$ and $A^{j-1}$, $1\le j\le k$. For any nonzero linear form $a$, $\sum_j a_j A^{j-1}$ vanishes at at most $k-1$ choices of $A$. Otherwise its dot product with $B$ is uniform. The local failure probability is at most $1/\ell+(k-1)/Q_\ell$.

Give all primes a common alphabet $[0,m)$ with $m=8L^2(8kL^3)^2$, interpreting a letter modulo $Q_\ell^2$ as the pair $A,B$ in the chosen basis. Relative frequencies change in total variation by at most $Q_\ell^2/m$. Thus a constraint at $\ell$ passes on at least $1-1/\ell-1/(4L^2)$ of this alphabet. If $\ell\nmid E$ there is no constraint. The good tuples form a **rectangle**, one set of letters per prime. Its volume is at least

$$\prod_{\ell\le L\ \mathrm{prime}}(1-1/\ell)\,(1-1/(2L^2))^L\ \ge\ \frac1{2L},$$

using $\prod_{j=2}^L(1-1/j)=1/L$. Apply the explicit [Linial–Luby–Saks–Zuckerman rectangle hitting set](../papers/llsz-rectangle-hitting.md) at density $1/(2L)$. Its construction time is polynomial in alphabet size, dimension and inverse density, all polynomial in $k,b$. For each resulting tuple, combine its local vectors coordinatewise by CRT to obtain $0\le u_j<P=\prod_{\ell\le L}\ell$. Some tuple passes every required small-prime constraint. We do not have to recognize it. The bit length of $P$ is at most $L\log_2 L$.

**Large primes.** For *each* resulting $u$ include the $L$ vectors $e_j=u_j+P t^j$, $0\le t<L$, $1\le j\le k$. None of these additions change the small-prime constraints. At a prime $\ell\mid E$, $\ell>L$, the polynomial $a_\ell\cdot u+P\sum_j a_{\ell,j}t^j$ is nonconstant and nonzero: the powers start at **one**, and $P\not\equiv0$. It has at most $k$ roots, and our $L$ trial integers are distinct modulo $\ell$. At most $kb<L$ trials are excluded across all the large primes. A surviving trial on the good small-prime tuple therefore has order exactly $E$. This includes $E=1$ vacuously.

[Hostile finite check](../checks/order_word_sieve.py): prime powers, different generators carrying different primes, an ordinary polynomial vanishing at every point of the prime field, and large-prime cancellation after CRT. The check does not implement or independently verify the LLSZ construction. Application: [[two-element-torus-gap-logarithm]]. No priority claim for the abstract black-box lemma.