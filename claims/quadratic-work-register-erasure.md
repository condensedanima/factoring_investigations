---
id: quadratic-work-register-erasure
title: A quadratic measurement of the short-log work register bounds the variance of its Fourier coherence
kind: lemma
status: proved
quantifier: "every odd squarefree semiprime N, all units g,x, every power-of-two window A at most ord(g) and every label j; variance bound uniform in j"
assumes: []
depends_on: [short-log-one-qubit-coherences]
superseded_by: null
tags: [phase-estimation, short-logarithms, work-register, Fourier-sums, fourth-moments]
---

In [[short-log-one-qubit-coherences]], the group element in the last register is encoded by its ordinary residue mod $N$, not by a generic label. Apply the phase $|y\rangle\mapsto e_N(vy^2)|y\rangle$ and the **additive** QFT mod $N$ to this register; measure $s$. The work register's reduced state before this operation is diagonal, so $s$ is exactly uniform at each fixed $v$. Conditional on $s$, the branch phase for a work value $y$ is $e_N(sy+vy^2)$. Choose $v$ uniformly as well and put

$$H_j(s,v)=A^{-1/2}\sum_{a=0}^{A-1} e_A(ja)e_N(sg^a+vg^{2a}).$$

A factor-free quantity on a geometric progression now replaces the work register:

$$ K(j)=\mathbb E_{s,v}\,H_j(s,v)\overline{H_j(sx,vx^2)}. $$

Indeed averaging the linear seed kills every pair except $g^a=xg^b$, on which the quadratic phases also cancel. This identity holds even with repeated orbit elements. It is the *complex* off-diagonal coherence, not an output probability. One does not sample a prescribed $j$ by this operation.

**Why use the quadratic seed?** For any coefficients $c_y$ on $\mathbb Z/N$,

$$ \mathbb E_{s,v}\left|\sum_y c_y e_N(sy+vy^2)\right|^4\ \le\ 4\left(\sum_y|c_y|^2\right)^2. $$

After expansion group ordered pairs $(y,z)$ by $(y+z,y^2+z^2)\bmod N$. At each odd prime dividing $N$, these data specify $yz$ as well, hence specify the unordered pair including repeated roots. There are at most $2\cdot2=4$ ordered CRT lifts. Cauchy–Schwarz in each fiber gives the bound. When $r\ge A$, orthogonality gives $\|H_j\|_2=1$ and the fourth moment is at most 4. Since $(s,v)\mapsto(sx,vx^2)$ permutes the seeds, the product estimator has second moment at most 4, including when $x=1$. This uses no distribution hypothesis on powers of $g$. A linear seed alone would instead leave unrestricted additive energy.

**A sufficient estimator contract.** A classical routine, uniformly polynomial time, that estimates $H_j$ with complex RMS error at most $1/64$ over uniform $(s,v)$ for each required dyadic $j$ in each injective useful window suffices for randomized splitting as in the cited claim. The routine is not supplied. To see why this *average* error suffices, clip its answer radially at radius 64. Clipping the true $H_j$ costs at most $\|H_j\|_4^2/64\le1/32$ in $L^2$, so the clipped estimator has total $L^2$ error at most $3/64$. The bias in the product mean is at most $2(3/64)+(3/64)^2<1/8$ by Cauchy–Schwarz, without requiring independence between the paired evaluations. The clipped product has modulus at most $64^2$. Independent seed pairs and bounded-mean estimation therefore give complex error $<1/4$ except with any specified failure probability $\eta$, in $O(\log(1/\eta))$ samples (absolute constants). Take a polynomial union bound. All seeds, twists, modular powers, and CRT-free arithmetic here are public.

**A failed evaluator.** Distinct individual orbit terms are orthonormal as functions of the seeds because of the linear seed. An approximation in the span of any fixed $s_0$ of the $A$ terms has squared RMS error at least $1-s_0/A$ on an injective window, even with optimal coefficients. Thus sparse subsampling with weights independent of the seed is not the missing estimator. This is not a barrier for nonlinear algorithms, recurrences or estimators of the product mean directly. Ordinary power-saving bounds for complete subgroup sums neither supply a phase nor attain this average approximation for incomplete, frequency-weighted powers. [Primary comparisons](../papers/short-log-work-measurements.md) · [finite check](../checks/short_log_coherence.py).