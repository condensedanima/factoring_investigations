---
id: common-scale-short-log-sampling
title: Classical sampling of repeated short-log Fourier measurements up to one shared odd scale
kind: theorem
status: proved
quantifier: "every dyadic Ekerå–Håstad box A=MB with |d|≤M and order at least A; every number of independent shots"
assumes: []
depends_on: []
superseded_by: null
tags: [quantum-simulation, Fourier-sampling, short-logarithm, Ekerå-Håstad]
---

Consider the actual [Ekerå–Håstad short-log measurement, §4.3](../papers/ekera-hastad.pdf): measure the work label $Y=g^a x^b$ for uniform coherent $(a,b)\in[0,A)\times[0,B)$, then positive-sign Fourier-measure both index registers, obtaining $J,K$. Assume $x=g^d$, $|d|\le M=A/B$ and $\operatorname{ord}(g)\ge A$. The sign of $K$ converts the convention $x^{-b}$ into ours. Sampling below uses neither $d$ nor the order. In the factoring application $d=(p+q-2)/2$ has the known parity of $(N-1)/2$, since their difference is $(p-1)(q-1)/2$.

On $T$ independent shots let $[\mathbf J]$ denote the vector of primary outcomes modulo **one simultaneous** odd multiplication modulo $A$. It is computed by multiplying by the inverse of the odd part of an entry of minimal 2-adic valuation (first such entry; leave the zero vector unchanged). Given parity choose $s=1$, $c=1-(d\bmod2)$; without parity choose $s=2,c=1$. In both cases $w=sd+c$ is odd and $R=(sK+c\lfloor BJ/A\rfloor)\bmod B$ is publicly computable. For odd $d$ and known parity, $R=K$ is the original label. For dyadic $H\mid B$, consider the record $(\mathbf Y,[\mathbf J],(\lfloor R_i/H\rfloor)_i)$.

**Sampler.** Draw the $Y_i$ by ordinary forward evaluations of $g^a x^b$. Independently draw uniform $U_i\bmod A$. Return $\mathbf Y,[\mathbf U]$ and $\lfloor(B/H)U_i/A\rfloor$ for each $i$. Its total-variation error is at most $T[4+8s(1+\log H)]/H$, or zero for $H=B$. In particular the number of interfering arms $B$ may be exponential. No Fourier sum or root-finding routine occurs in the sampler.

**Proof.** For a work label $y$, the integer lifts $e=a+db$ have common residue modulo $\operatorname{ord}(g)$ and occupy an interval of length at most $A+(B-1)|d|\le2A$. At most two occur at $y$. Each has a contiguous interval $I_e$ of $b$ values. Write $n_y$ for the number of lifts and $L_y=\sum_e|I_e|$ for the fiber size. Since at most one $a$ occurs for each $b$ at $y$, $J$ is uniform independently of $y$ by orthogonality in $K$. For $e(t)=\exp(2\pi it)$, the density of $K=k$ conditional on $y,j$ is
\[
 \frac1{B L_y}\left|\sum_{v\text{ lift of }y}e(jv/A)\sum_{b\in I_v}e(b(k/B-dj/A))\right|^2.
\]
At circular distance $z>0$ from $Bdj/A$ the inner modulus is at most $B/(2z)$. Summing the squared bound at distances at least $D\ge1$, and averaging $y$ with weights $L_y/(AB)$, gives conditional tail probability at most $\sum_y n_y^2/(AD)\le4/D$ for **each** $j$. Here $\sum_y n_y$ counts occupied lifts and is at most $2A$.

Couple by $U_i=wJ_i\bmod A$. These are uniform, independent of $\mathbf Y$, and their orbit is exactly the reported one. The circular distance of $R_i$ from $BU_i/A$ is at most $1+s\operatorname{dist}_B(K_i,BdJ_i/A)$. Each unit-width shell of distances of $BU_i/A$ to a bin boundary has probability at most $2/H$ on this dyadic grid. Summing the preceding $4/D$ tail at those distances bounds crossing a boundary by $[4+8s(1+\log H)]/H$. Union-bound the shots. Only the coupling uses $w$, never the algorithm.

**What survives.** For known parity, dephasing the $b$ arms gives independent uniform secondary bins even after conditioning on the primary orbit and work labels. At fixed primary representative $z$, the sampler's bin vector belongs to the set obtained by trying a single odd multiplier on $z$. This set has at most $A/2$ elements. Hence its law and the dephased law have TV distance at least $1-(A/2)(H/B)^T$; subtract the sampler error for the actual experiment. For fixed $T$ this is an efficient distinction (fixed-dimensional integer interval feasibility). At $B\asymp M^{1/k}$ for fixed $k$, fixed $T>k+1$, and $H$ a growing polynomial of the input bit length, the distinguishing advantage tends to one. The old one-register rounding theorem [[rounded-orbit-fourier-sampler]] did not simulate these $b$-arm correlations, and the mean-fiber cost in [[sparse-fiber-tested-fourier-simulation]] can grow as $B$ for a single shot here.

**The missing information.** Shear the **same** measurements by offsets $c$ and $c+2$, now using $K+\lfloor c'BJ/A\rfloor$ for offset $c'$ and known parity. Each marginal admits the sampler above: the floor error is below one, including at $c+2$. The pair of marginals is insufficient to simulate their joint distribution. If an odd primary pivot occurs, write $J_i=u z_i\bmod A$ with $u$ odd. The two ideal bin systems have slopes $h_0=(d+c)u$ and $h_2=(d+c+2)u\bmod A$. For each system a bin $b_i$ gives the exact integer inequality
\[
 MH b_i\le h z_i-A t_i<MH(b_i+1).
\]
With $\alpha=H/B$, a competing slope requires $\|vJ_i/A\|\le\alpha$ on all shots for the same nonzero $v$. If $A/\gcd(A,v)<1/\alpha$, this forces its denominator to divide every $J_i$, impossible with an odd pivot. For larger denominators the probability per row is at most $3\alpha$ by counting the grid. A union bound over $v$ works for both slopes. The probability of failure, including bin errors and no odd pivot, is at most $2T[4+8(1+\log H)]/H+2^{-T}+A(3H/B)^T$. Solve the two fixed-dimensional systems, halve $h_2-h_0$ to find $u\bmod A/2$, and divide $h_0$ by $u$ modulo $A/2$. This recovers $0\le d<M$ for $B\ge4$. In particular the missing scale is an obstruction on the *same* short-log data, not a change of factoring problem. We have no blind sampler for the paired readout.

[Full derivation, wrapping cases, public clocks and interval estimator](../log/joint-short-log-construction.md). [Executable finite QFT checks, 212-bit blind-sampler and known-log paired control](../checks/joint_short_log_construction.py). The latter deliberately uses a known-log generator only to check the paired decoder, not to run the blind sampler.
