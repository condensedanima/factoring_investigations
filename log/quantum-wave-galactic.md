# Quantum wave: galactic simulators built on the actual circuits

4 December 2026. Scratch note. Inputs: [Shor](../papers/shor.md), [black-box normalizers](../papers/black-box-normalizers.md), [December quantum access](../papers/quantum-access-december.md), [one-bit theta](2026-12-04-one-bit-theta-and-oriented-norms.md). Check: `python3 checks/quantum_wave_galactic.py` (Python, NumPy, SymPy, PARI/GP; versions printed). The first class-composition diagnostic failed; the original error and the replacement are distinguished below.

## 0. The wall

Every earlier route reads a circuit through its output law or an aggregate statistic. For Shor's first register that law is one complete sum over the hidden orbit:

$$P(c)=2^{-2n}\sum_{|\delta|<2^n}(2^n-|\delta|)\,\mathbf 1[r\mid\delta]\,e(c\delta/2^n),\qquad r=\operatorname{ord}_N(a).$$

The membership test $\mathbf 1[r\mid\delta]=\mathbf 1[a^\delta\equiv1]$ is public. The linear representation bound below concerns a fixed time-homogeneous recurrence for this sequence, not a lower bound for arbitrary samplers, dynamic programs, or circuits inspecting modular arithmetic.

## 1. Mechanism I: signed-digit path simulator (semiclassical QFT and Heisenberg shift operators)

**Quantum procedure.** Direct implementation with public gates: Hadamards on $n$ exponent qubits, controlled multiply-by-$a^{2^k}$ on the work register, $\mathrm{QFT}_{2^n}$, trace the work register. Weak sampling of $c$ is factoring-equivalent (BPP); no rare amplitude is involved.

**Exact formula, derived twice.** In the Heisenberg picture $\mathrm{QFT}^\dagger|c\rangle\langle c|\mathrm{QFT}$ is a product of one-qubit projectors; each $\sigma^\pm_k$ conjugates to $\sigma^\pm_k\otimes M_k^{\pm1}$, and the $M$'s commute. Equivalently, group the pairs $(x,x')$ by the signs of $x_k-x'_k$. Both give, with $\mathcal S_n=\{-1,0,1\}^n$ and $D(s)=\sum_k s_k2^k$:

$$P(c)=2^{-n}\sum_{s\in\mathcal S_n}2^{-|s|}\,e\!\big(cD(s)/2^n\big)\,\mathbf 1\big[a^{D(s)}\equiv1\pmod N\big].$$

Verified against the statevector to $10^{-12}$ on five instances. The semiclassical cascade ([Griffiths–Niu](https://arxiv.org/abs/quant-ph/9511007)) is the same object conditional bit by bit: the first measured qubit has $P(\pm)=\tfrac12(1\pm\mathbf 1[r\mid2^{n-1}])$ (verified), and the $k$-th conditional bit is a public-weight sum of $\mathbf 1[r\mid\pm2^j+\sum_{t\in T}\pm2^t]$ over $T$ inside the already measured positions (derivation only; the $k$-th bit was not simulated).

**Weight hierarchy.** Let $w^*(a)$ be the minimum weight of a nonzero path satisfying $a^{D(s)}=1$, or infinity if none exists. Truncation to paths of weight at most $w$ is identically $2^{-n}$ for $w<w^*$; at $w^*$ and thereafter the terms at $c=0$ add with positive signs. The truncated Fourier series need not itself be a probability distribution. The blind case is decidable by enumerating $O(n^w)$ signed words at fixed $w$. Weight one tests a power of two in the window; weight two tests repetition or inversion on the squaring ladder. This does not resum high weights.

**Marginals** (both directions observed on all instances): $c\bmod 2^k$ is uniform iff $r\gg\min(v_2(r),n-k)\ \ge 2^k$; the top $k$ bits are uniform iff $2^k\mid r$ or $r\ge2^n$. This reproduces the workspace's dyadic band blindness from the Heisenberg side.

| $N$ | $a$ | $n$ | $r$ | $w^*$ | uniform at $w=$ |
|---:|---:|---:|---:|---:|---|
| 115 | 6 | 5 | 11 | 3 | 0, 1, 2 |
| 21 | 2 | 6 | 6 | 2 | 0, 1 |
| 35 | 2 | 6 | 12 | 2 | 0, 1 |
| 143 | 7 | 8 | 60 | 2 | 0, 1 |
| 143 | 5 | 8 | 20 | 2 | 0, 1 |

**Failed step.** I tried to re-sum the $3^n$ paths with fewer than $r$ states. Writing $N_n(D)=\sum_{D(s)=D}2^{-|s|}$ (an automatic function of the binary digits of $D$), the sum is the $r$-fold decimation $\sum_{m\ne0}N_n(mr)e(cmr)$. Multiplication by $r$ in binary is a transducer with $r$ carries. The wall again.

The missing computation is efficient summation over large weights, not pointwise testing of signed words. The controls compare the uniformity flag to the complete small circuits; they include a power-of-two order and a period exceeding the entire register.

## 2. Beyond cyclic Shor, same simulator

**(a) Two registers, two small-prime bases** (the ideal-$\mathrm{QFT}$ core of Regev-type order finding; Regev's Gaussian window is replaced by the uniform box). With $h(D)=a_1^{D_1}a_2^{D_2}\bmod N$:

$$P(v)=2^{-2m}\sum_{s\in\mathcal S_{2m}}2^{-|s|}\,e(\langle v,D(s)\rangle/2^m)\,\mathbf 1[h(D(s))=1].$$

Exact on five instances. Blind below $w^*$, now the least weight of a signed-digit *relation* among the ladder elements $a_i^{\pm2^k}$: $N=143,(2,3)$: $w^*=2$ because $2^4 3^2=144\equiv1$; $143,(2,5)$: 3; $323,(2,3)$: 2; $323,(5,7)$: 4; $143,(3,5)$ with $m=5$: 2. *Heuristic, unproved:* with $d\approx\sqrt n$ bases there are at most $2md$ ladder elements, so the expected number of weight-$w$ relations is about $(2md)^w/N$, empty for $w\le n/\log(2md)$. This is where Main's note that multi-register joint structure remains open applies: the joint structure is exactly the relation lattice, and the weight hierarchy does not see it.

**(b) Class group: failed formula, repaired finite experiment.** The recalled composition formula $b_3=b_2+2a_2(v(b_1-b_2)/2-wc_1)\bmod 2a_3$ fails the discriminant test even at $D=-84$; it is not a valid general composition law. The replacement uses PARI's `qfbcomp` on reduced forms. The fixture checks the inverse, identity and associativity tables, genus signs against the actual subgroup of squares, and the measured Shor circuit against the signed-word formula. At $D=-39$ the form $[3,3,4]$ represents $61$ at $(3,2)$; it is the nonidentity involution in the principal genus. Thus odd class order implies principal genus, but not conversely. This concerns the class group, not the separate Gaussian projective-order theta identity. Enumerating the entire class table for this check is not a proposed polynomial-time simulation.

## 3. Mechanism II: linear-complexity boundary

The minimal dimension of a fixed linear representation $u^\top A^m v$ of the whole sequence $\mathbf 1[r\mid m]$ is exactly $r$ over any field. Its $r$-by-$r$ Hankel matrix on $0\le i,j<r$ is a permutation matrix; a representation of dimension $k$ gives Hankel rank at most $k$. A cyclic shift achieves equality. Block D checks Berlekamp–Massey on seven periods. Neither argument bounds nonlinear simulation, a binary-exponent circuit, or an arbitrary tensor-network layout.

## 4. Two directions not run

* **Fourier-dual sampler for Regev's dual sample.** The law's Fourier coefficients are the public membership oracle of the relation lattice; a Gaussian smoothing of width $\sigma$ is within $\theta$-function error of uniform once $\sigma$ exceeds the reciprocal shortest-vector length. This reduces to [the sampling model](../papers/regev-character-sample-access.md); no new content.
* **Adiabatic and stoquastic Monte Carlo on the multiplier penalty Hamiltonian.** This is general P=BQP, not arithmetic. Gap closing for penalty Hamiltonians: [Altshuler et al., PRL 101, 170503 (2008)](https://arxiv.org/abs/0803.3971), [PNAS 2010](https://www.pnas.org/doi/10.1073/pnas.1002116107), [Albash–Lidar, RMP 90, 015002, §VII.7](https://arxiv.org/abs/1611.04471). Seen as search results only; author lists and sections beyond the snippets not checked.

## 5. Direct implementation, factor-first, weak sampling, rare amplitude

| target | quantum status |
|---|---|
| Shor and Regev at decoding precision | direct public circuits; a sufficiently accurate joint sampler suffices for randomized factoring |
| Shifted characters ([van Dam–Hallgren–Ip §5.1](../papers/van-dam-hallgren-ip.md)) | direct given the specified character; the hidden local character on a semiprime is not supplied by its public Jacobi symbol |
| Chosen Salié intensity; compressed Gaussian theta bit | no direct chosen-intensity evaluator found; the theta bit does have a direct quantum projective-order circuit, as distinguished in the [catalog](2026-12-04-quantum-simulation-wave.md) |
| Order of a supplied class | ordinary quantum order finding with public form composition; no classical whole-law simulator found for large unknown order |

## 6. Non-intersection with the new obstruction

[shor-coin-generator-blind-obstruction](../claims/shor-coin-generator-blind-obstruction.md) kills generator-blind menus of predictors of a conditional sign. Mechanism I's terms $\mathbf 1[a^{D(s)}=1]$ are exact tests, invariant under $a\mapsto a^u$ on a fixed subgroup, and the truncation is exactly uniform below $w^*$. Consistent, independent, no overlap.

## 7. Falsifier

One run of blocks A and B on new parameters falsifies the only general statements made here: an instance where the weight-$w$ truncation is non-uniform although no signed-digit path of weight $\le w$ satisfies the oracle, or uniform although one does. Both blocks assert the equivalence and raise.

## 8. Primary sources

* R. B. Griffiths, C.-S. Niu, [Semiclassical Fourier Transform for Quantum Computation](https://arxiv.org/abs/quant-ph/9511007), PRL 76 (1996). Search result only.
* N. Yoran, A. J. Short, [arXiv:0706.0872](https://arxiv.org/abs/0706.0872). Workspace note exists.
* Pauli propagation: [González-García et al.](https://arxiv.org/abs/2407.16068), [A Practical Guide to using Pauli Path Simulators](https://arxiv.org/abs/2507.10771), [Shao et al., operator complexity](https://arxiv.org/abs/2510.22311). Search results only. I did not check whether any treats ladder-plus-QFT circuits, so **priority for the weight-blindness statement is unchecked**.

## 9. Bugs met while building the check

Permutation direction ($|y\rangle\mapsto|by\rangle$ needs `np.ix_`), a missing Hadamard layer, a wrong two-register weight, a register-order swap, and a normalization that mapped $b=a$ to $-a$. Block A passed throughout the first two because the order is the same for $a$ and $a^{-1}$.
