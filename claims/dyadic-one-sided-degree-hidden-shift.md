---
id: dyadic-one-sided-degree-hidden-shift
title: Classical cyclic hidden shifts in time singly exponential in the Boolean degree of one label
kind: theorem
status: proved
quantifier: "every n,m,d, every oracle f from Z/(2^n) to F_2^m of Boolean degree at most d, and every exact cyclic translate g of f"
assumes: []
depends_on: []
superseded_by: null
tags: [hidden-shift, dihedral-HSP, classical-simulation, binary-carries, query-complexity]
---

Let $f,g:\mathbb Z/2^n\to\mathbb F_2^m$ be **evaluation oracles**, $g(x)=f(x+s)$ for an unknown ordinary integer shift. Only $f$ has a degree promise: on the $n$ binary digits of $x$, every output coordinate has multilinear degree at most $d$ over $\mathbb F_2$. A classical randomized algorithm returns the full coset of possible shifts with probability at least $1-\epsilon$ in $2^{O(d)}\operatorname{poly}(n,m,\log(1/\epsilon))$ time and queries. No truth table, low-degree representation, inverse label, or bound on the degree of $g$ is supplied. In particular this is polynomial time for $d=O(\log(n+m))$. The dependence on $d$ must be exponential in the worst case, even with injective labels.

**What to return.** If $f$ is nonconstant let $b$ be its highest essential binary position (positions start at zero). The least cyclic period is exactly $2^{b+1}$: $2^{b+1}$ is a period and $2^b$ is not, and every subgroup of a cyclic $2$-group has power-of-two index. Return $(s\bmod 2^{b+1},b+1)$. For a constant return $(0,0)$. All subsequent reductions of integer arguments respect the actual periods.

**Finding essential variables.** Query $f(x)\oplus f(x\mathbin{\mathrm{xor}}2^i)$ at uniform $x$. It is identically zero for an inessential bit and otherwise has a nonzero coordinate of degree at most $d-1$. A nonzero Boolean polynomial of degree $e$ is nonzero on at least $2^{-e}$ of the cube: the derivative in any variable of a highest monomial reduces degree by one and a nonzero derivative requires a nonzero endpoint. Independent sampling therefore finds $b$ (or recognizes a constant) with the stated per-test error. This is the only place where an XOR shift is confused with neither integer addition nor the unknown shift: it is a local test on the **base** oracle.

**Affine base case.** For $d=1$ write $f(x)=c_*+\sum_{i\le b}c_i x_i$, $c_b\ne0$. Read the needed coefficients at zero and the unit words. If $b=0$, comparing $g(0)$ with $f(0),f(1)$ settles the shift. Otherwise set $a=2^{b-1}$. Then
\[
 g(x+a)\oplus g(x)=c_{b-1}+c_b\,\operatorname{bit}_{b-1}(x+s).
\]
Adding $a$ flips bit $b-1$ and toggles bit $b$ exactly when a carry leaves bit $b-1$; lower bits cancel. Thus two oracle calls at a time read an ordinary square wave. Its values at $x=0,a$ differ; there is exactly one jump on $(0,a]$. Binary search finds its first new value, say at $j$. If it rises, $s=a-j\bmod 2^b$; if it falls, $s=-j\bmod 2^b$. Of the two possible lifts modulo $2^{b+1}$, the correct one is determined by $g(0)$ since $c_b\ne0$. The constant and zero-dimensional cases need no search.

**Degree descent ($d\ge2$).** After eliminating inessential leading positions let $D=2^b$. Take the central differences $f_1(x)=f(x+D)\oplus f(x)$ and $g_1(x)=g(x+D)\oplus g(x)$. They have period $D$, and $g_1(x)=f_1(x+s)$. On $b$ bits the base $f_1$ has degree at most $d-1$ and is not the zero function; it is the coefficient of bit $b$ in the algebraic normal form of $f$. Recurse on this pair. Obtain $t=s\bmod 2^h$ and the period $2^h$ of $f_1$, allowing $h=0$. Find $0\le v<2^h$ with $c=f_1(v)\ne0$ by independent sampling, again at success probability at least $2^{-(d-1)}$ per try.

Put $M=b-h$, $s'=(s-t)/2^h$, and on $\mathbb Z/2^{M+1}$ set
\[
 P(y)=f(2^h y+v),\qquad Q(y)=g(2^h y+v-t).
\]
These are evaluable without $s'$, and $Q(y)=P(y+s')$. The coefficient of the top binary digit of $P$ is the **constant nonzero vector** $c$, since the lower $h$ bits were fixed and $f_1$ has period $2^h$. Write $P=A(y_0,\ldots,y_{M-1})+c y_M$; $A$ has degree at most $d$. If $M=0$, $Q(0)$ gives the single missing bit. Otherwise form the quarter-period differences
\[
 B(y)=P(y+2^{M-1})\oplus P(y),\qquad C(y)=Q(y+2^{M-1})\oplus Q(y).
\]
Viewed on $M$ bits, $C(y)=B(y+s')$ and
\[
 B(y)=(\partial^{\mathrm{xor}}_{M-1}A)(y_0,\ldots,y_{M-2})+c\,y_{M-1}.
\]
The first term is independent of the toggled bit. The second is the actual integer carry into bit $M$. Thus $B$ has degree at most $\max(1,d-1)$ and has **full period** $2^M$. A second recursive call yields $r=s'\bmod 2^M$. Compare $Q(0)$ with $P(r)$: the alternative $P(r+2^M)$ differs by $c$. Return $t+2^h(s'\bmod 2^{M+1})\bmod 2^{b+1}$. In particular, if the first central difference was constant it leaked no bits at all; the second descent still works. No recursion assumes that the other oracle has small Boolean degree.

**Resources.** The tree has depth at most $d$ and at most $2^d$ nodes. A query at depth $j$ uses at most $2^j$ original evaluations. There are $O((n+1)2^d)$ sampled tests in the tree. Cap each at $O(2^d(d+\log((n+2)/\epsilon)))$ trials and declare failure if a required nonzero witness is not found. A conditional union bound covers adaptive nodes, including misidentifying an essential position. All indices are $O(n)$ bits. The finite bound on the recursion holds also on failed trials if unexpected answers cause an abort.

**Query lower bound, even for injective functions.** For $1\le k\le n$ write an input as $(u,v)$ with $n-k$ low and $k$ high bits. Let $f(u,v)=(u,\pi(v))$ for a uniform random permutation $\pi$ of $2^k$ words, and $s=2^{n-k}z$ for a uniform $k$-bit integer $z$. Thus $g(u,v)=(u,\pi(v+z))$ and the degree of $f$ is at most $k$. Run a deterministic $q$-query procedure on two independent label tables with distinct random labels assigned without replacement **across both tables** (repeated input within a table gets its old label). Until an index $v$ at the first table equals an index $w+z$ at the second this couples to the true transcript. The independent transcript forbids at most $q^2$ differences $z$; it also produces one final guess unrelated to uniform $z$. Success is at most $(q^2+1)/2^k$ for $q\le 2^k$. The bound passes to randomized algorithms by averaging. Taking $k=d$ gives $\Omega(2^{d/2})$ queries for bounded error. Without injectivity a single marked residue of period $2^d$, even with the base publicly known, already gives $\Omega(2^d)$. These bounds classify the exponential dependence up to constants in the exponent, not an exact optimal query count.

**Which quantum experiment.** For injective labels, evaluating either oracle conditioned on a branch bit, then measuring the label of a uniform superposition of $(b,x)$, creates $(|0,x\rangle+|1,x-s\rangle)/\sqrt 2$. This is the cyclic hidden-shift, or dihedral reflection, coset state. The oracle algorithm above extracts the actual reflection, hence can also sample its ideal two-branch Fourier readout; it is *not* an algorithm on supplied quantum states alone. The promise concerns the public encoding of the rotation labels and is not invariant under arbitrary relabeling. In particular neither the dyadic group nor a low-degree informative label has been supplied for Shor order finding; the result does not factor integers. See [Kuperberg's general dihedral HSP](https://arxiv.org/abs/quant-ph/0302112) and the different short-log phase-state experiment [[short-log-tapered-dihedral-states]].

[Standalone oracle algorithm and exact small controls](../checks/dyadic_carry_hidden_shift.py).
