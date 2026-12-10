---
id: shor-coin-shifted-jacobi-obstruction
title: No translated Jacobi test on a long modular orbit predicts the first Shor coin
kind: obstruction
status: proved
quantifier: "all odd squarefree N>1, all unit bases of odd order r>1, every choice of unit shift, and every good clock entry"
assumes: []
depends_on: [shor-first-informative-coin, typical-long-shor-prefix]
superseded_by: null
tags: [Shor, phase-prediction, Jacobi-sums, orbit-completion]
---

Consider the actual conditional bit of [[shor-first-informative-coin]]. From the public prefix $x$ compute the orbit label $z=b^{\lfloor x/s\rfloor}\bmod N$ and use the sign $(\frac{z+t_c}{N})$, where $c=x\bmod s$ and $t_c$ is any unit chosen from $N,b,H,s,c$, before seeing the quotient $\lfloor x/s\rfloor$. At a zero use a fair sign. The absolute excess agreement of this classical predictor is
$$O\!\left(\frac{\sqrt N\log(2r)}r\right),$$
uniformly in the shifts. In particular the bound is exponentially small in the input length if $r\ge N^{1/2+\delta}$ for fixed $\delta>0$. Even optimizing the shifts with unlimited offline computation cannot help in this family. A proper gcd encountered at a zero may of course be taken as a factor; the bound concerns sign prediction. It also applies to a bounded mixture of predictors, or to signed linear combinations with the corresponding factor for their total absolute weight. It does not cover shifts chosen as arbitrary functions of $x$.

**Proof.** Write $J=(\cdot/N)$, and $C(k)=\sum_{j<r}J(b^j+t)e^{-2\pi i k j/r}$. The character $b^j\mapsto e^{-2\pi i k j/r}$ extends from $\langle b\rangle$ to the unit group. Average all its extensions: their average agrees on the subgroup and is zero off it by orthogonality. Thus $C(k)$ is an average of complete sums $\sum_{z\in(\mathbb Z/N)^\times}\psi(z)J(z+t)$. Each is a product of local Jacobi sums up to unit scalars. At an odd prime $p\mid N$, $t$ is nonzero and the quadratic character is nontrivial. The local sum has modulus $\sqrt p$ if both multiplicative characters and their product are nontrivial, and modulus one in the trivial-$\psi$ or inverse-character cases. See [Conrad, Thm. 2.4 and Cor. 2.5](../papers/conrad-gauss-jacobi.md); the latter exceptions also follow by translation or $z\mapsto z/(z+t)$. Hence $|C(k)|\le\sqrt N$ for every $k$, without knowing or computing a character extension.

For any real $\beta$ and an interval of $m\le r$ successive exponents, Fourier completion of $J(b^j+t)e^{2\pi i\beta j}$ costs $O(\log(2r))$ times that complete bound. Indeed the sum over $k$ of the geometric-sum magnitudes is $O(r\log(2r))$ by $\min(m,1/(2\|\beta-k/r\|))$ in distance order; inversion divides by $r$. Split the prefix $0\le x<H$ into its $s$ clock positions. Each remaining interval has at most $r$ exponents. The real harmonic appearing in the true conditional sign therefore has correlation at most $O(s\sqrt N\log(2r)/H)$. Use $sr=R\le 3H/2$. Choosing $t=0$ instead gives a constant sign in each clock column since $b$ has odd order; this is not the unit-shift theorem.

On the balanced random prime/base distribution in [[typical-long-shor-prefix]], the long-odd-order regime is not exceptional: the typical total order is $N/\operatorname{polylog}N$ up to a lower bound; a power of two $2^k$ exceeding a chosen power of $\log N$ divides either neighbor $p-1,q-1$ with probability $O(\log N/2^k+\log N/\sqrt N)$ by counting integers in the prime shell. Thus the odd part exceeds $N^{1/2+\delta}$ with probability tending to one for any fixed $\delta<1/2$. No uniform claim about all bases is needed.

[Finite direct complete and incomplete tests, including all unit shifts at one balanced input](../checks/shor_jacobi_coin.py).
