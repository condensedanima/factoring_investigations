# Bach and Charles: The hardness of computing an eigenform

Eric Bach and Denis Charles. [arXiv:0708.1192v2](https://arxiv.org/abs/0708.1192v2), Aug. 2007 · [PDF](bach-charles.pdf).

Theorem 2.2: fix a normalized, non-CM cuspidal Hecke eigenform of even weight. A polynomial-time algorithm for its exact Fourier coefficients at arbitrary binary indices yields polynomial-time factoring on a **density-one subset of products of distinct odd primes**. §2 fixes the coefficient-field representation, level and character. The reduction uses $a(N)$ and $a(N^2)$; simultaneous vanishing of the relevant prime coefficients is an exception. Example 2.3 treats Ramanujan's $\tau$.

A prime-index coefficient algorithm does not cover these composite indices. Multiplying the coefficients of the prime factors assumes the information sought. For a simpler coefficient target whose limitations are explicit, see the [four-square series](bostan-christol-dumas.md).

On the split CM family there is no density exception. For $y^2=x^3-x$ and $N=pq$ with $p,q\equiv1\bmod4$, the Jacobi identity in [[quartic-trace-ratio]] gives $0<|a_r|\le2\sqrt r<r$ at both primes. Given $A=a_N$ and $B=a_{N^2}$, §2 equations (1)–(3) give $A=a_pa_q$ and $B=(a_p^2-p)(a_q^2-q)$. The roots of $Z^2-(A^2+N-B)Z+NA^2$ are $qa_p^2$ and $pa_q^2$; either gives a factor by gcd. An ordinary character sum modulo $N^2$ is not $a_{N^2}$. Remark 2.6 explains the general CM exception, and Corollary 2.8 uses Lehmer's conjecture for the Ramanujan form.
