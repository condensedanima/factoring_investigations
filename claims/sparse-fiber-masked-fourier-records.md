---
id: sparse-fiber-masked-fourier-records
title: A near-full statistical Fourier sample of an arbitrary sparsely colliding forward function
kind: theorem
status: proved
quantifier: "all finite one-dimensional function graphs with a supplied bound on size-biased mean fiber size, and all efficient finite-alphabet postprocessing tags"
assumes: []
depends_on: [programmable-short-log-quantum-sampler]
superseded_by: null
tags: [Fourier-sampling, quantum-simulation, hidden-period, list-decoding]
---

Let $f:[0,A)\to Y$ be forward computable, $z_x$ a computable unit phase, and $\kappa\ge A^{-1}\sum_y |f^{-1}(y)|^2$. Measure the work $y$ from $A^{-1/2}\sum_x z_x|x,f(x)\rangle$ and Fourier-measure its first register at $J$. Let $T(P,y,J)$ be a public program with at most $M$ distinct tags on any one reported bin. There is a classical statistical simulator of
\[
  (P,y,\lfloor ((PJ)\bmod A)/P\rfloor,T(P,y,J))
\]
within $\epsilon$ TV, with expected runtime polynomial in $\log(2A),M,\kappa,1/\epsilon$ and the evaluation costs. The independent public prime $P\nmid A$ is drawn from the polynomial range specified by the algorithm. Each bin has at most $P$ possible exact labels. Both the bin and the arbitrary tag of the **unrounded** frequency are reported. This is not true here of an adversarially fixed prime. The forward function need not be periodic. Unlike [[sparse-fiber-tested-fourier-simulation]] this outputs an exponentially large joint record, not an approximation to a caller's single test. The latter theorem still applies to tests on the unmasked raw word and to general product groups.

**Why forward queries suffice.** Sample uniform $w$ and set $y=f(w)$. Put $s=|f^{-1}(y)|$; discard fibers with $s>H=\lceil8\kappa/\epsilon\rceil$ in the error analysis, at cost at most $\epsilon/8$, without asking the algorithm to recognize them. For an ordinary signed lag $\ell$ define
\[
 W_y(\ell)=A^{-1}\mathbb E_P\sum_{D,i}\left|\sum_{j:\,D(j)=D,\,T(P,y,j)=i}e_A(\ell j)\right|.
\]
From $y$ **alone**, use the small-prime displaced DFT and the CRT interpolation in [[programmable-short-log-quantum-sampler]]. A term with $W_y(\ell)>\epsilon/(4H)$ gives, with inverse-polynomial probability, a report $-A\nu=\ell\bmod P$. In detail a full bin has $j_h=D+P^{-1}h\bmod A$ and $e_A(\ell j_h)=e_A(\ell D)e_P((\nu+\ell/A)h)$. Sample a uniform distinct tag in the cell, evaluate its indicator on all $P$ points, and try a random grid displacement in $[-1,1]$. Parseval samples $\nu$ at squared normalized transform weight. The incomplete bin contributes $<2Z/A$ to $W_y$ at $P\le2Z$; use a full forward scan instead when $A<32HZ/\epsilon$. The bound $W_y$ implies an appreciable peak on a nonnegligible fraction of the chosen bins and tags. Repeating and list-decoding the signed integers finds each heavy true lag with failure $\epsilon/(16H^2)$; there are fewer than $H^2$ true lags on a good fiber. The [full constants and proof](../log/sparse-masked-graph-implementation.md) also cover local tags whose names are not known before querying their bin.

Connect two true preimages of $y$ when their difference is on the resulting common list, up to sign. Starting at $w$, breadth-first search its component using only the forward tests $f(x\pm\ell)=y$ in the interval. Cap the exploration at $H$ vertices. The common list must be independent of $w$ conditional on $y$: then the component is selected with probability proportional to size. Sample its coherent phased Fourier distribution by uniform rejection with acceptance $|\sum_{x\in C} z_x e_A(jx)|^2/|C|^2$, of mean $1/|C|$. Relative to the true law only cross-component pairs are missing. Their TV cost on this exact record is at most $(2s)^{-1}\sum_{x,x'\text{ in different components}}W_y(x-x')$. Every such lag on a good, successfully learned fiber has weight at most $\epsilon/(4H)$. Extra edges cannot hurt; edge membership is verified. The finite-precision bound and fresh output prime are part of the [runnable algorithm](../checks/sparse_masked_graph.py).

For the ordinary short Shor clock $f(a)=g^a$, one may take $\kappa=\lceil A/\operatorname{ord}(g)\rceil$ or any public upper bound. This does not give polynomial complexity for the long continued-fraction clock $A\asymp N^2$. No period claim follows from the generic construction.
