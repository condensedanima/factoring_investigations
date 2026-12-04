---
id: short-log-tapered-dihedral-states
title: A tapered short-log experiment supplies dihedral phase qubits with quadratic boundary loss
kind: lemma
status: proved
quantifier: "every nonwrapping cyclic orbit window, and all distinct odd semiprimes by recentering on a successful random base"
assumes: []
depends_on: [short-log-one-qubit-coherences]
superseded_by: null
tags: [dihedral-hidden-shift, Kuperberg, phase-estimation, tapering, short-logarithms]
---

Replace the flat exponent window in [[short-log-one-qubit-coherences]] by normalized amplitudes $w_0,\ldots,w_{A-1}$. In a nonwrapping window $x=g^u$, $0\le u<A$, $r\ge A+u$, the QFT label $j$ is still exactly uniform. The conditional qubit has diagonal entries $1/2$ and upper off-diagonal $v(u)e_A(ju)/2$, where $v(u)=\sum_{a=0}^{A-1-u}w_{a+u}\bar w_a$. The ideal dihedral sample at label $j$ is the qubit proportional to $|0\rangle+e_A(-ju)|1\rangle$. A real nonnegative envelope gives joint classical–quantum trace distance $(1-v(u))/2$ from that ideal sample. The uniform window gives loss $1-v(u)=u/A$.

Choose instead $w_a=\sqrt{2/(A+1)}\sin(\pi(a+1)/(A+1))$. This is efficiently preparable: in uniform superposition rotate an ancilla by the indicated angle and condition on the sine output; success $(A+1)/(2A)$, with standard reversible arithmetic to precision $\delta$ in time polynomial in $\log A,\log(1/\delta)$. With zero extension to the integer line and bilateral shift $S$, the sine recursion and its zero endpoints give $\langle w,Sw\rangle=\cos(\pi/(A+1))$. Telescoping $S^u-I$ gives

$$1-v(u)=\tfrac12\|(S^u-I)w\|^2\le u^2[1-\cos(\pi/(A+1))]\le \pi^2u^2/[2(A+1)^2].$$

This quadratic scaling cannot be improved in order by choosing another common length-$A$ envelope. For $0<u<A$, $|v(u)|\le\cos(\pi/(\lceil A/u\rceil+1))$. Indeed, compress $S^u$ to the interval and order coordinates by residue mod $u$: its summands are truncated shifts along paths of length at most $\lceil A/u\rceil$. The Hermitian part of a length-$l$ shift rotated by any phase is unitarily equivalent to the path adjacency divided by 2 and has top eigenvalue $\cos(\pi/(l+1))$; maximize the real part over the rotation. This concerns state fidelity, not a lower bound on a particular decoder's tolerance of noise.

**Transfer to an actual hidden-shift primitive.** To supply up to $T$ phase qubits with constant total trace-distance loss $<1/32$, use public offsets as in the cited claim on the scale $2A\le d<4A$, but with bucket width at most $A/(16\sqrt T)$ (floor if possible, otherwise enumerate individual candidates). On the correct bucket $u=d-c$ is below that width, and a base generating the larger prime component has $r>d$. The product-state telescoping bound is $T(1-v(u))/2<1/32$; it remains valid for a sequential consumer by trace-distance contraction and the hybrid argument. Gate errors can each be $o(1/T)$. There are $O(\sqrt T)$ buckets per scale instead of $O(T)$ for the same simple bound with a rectangular window, and only $O(\log N)$ scales. For $T$ at least $\lceil\log_2 A\rceil+4$, the [Bacon–Childs–van Dam pretty-good measurement, Theorem 2](../papers/dihedral-phase-measurements.md) distinguishes ideal shifts with constant success (covariance makes it uniform in the shift). This is a sample bound, not an efficient realization of their measurement.

[Kuperberg's sieve](../papers/dihedral-phase-measurements.md) instead gives a genuine subexponential quantum consumer. Its elementary merge produces a phase label $j_1+j_2$ or $j_1-j_2$, keeping the *qubit* with that phase, not just doing classical arithmetic on the two labels. For the parity recursion, once the low $i$ bits $b$ of $u$ are recovered, use $g_i=g^{2^i}$, $x_i=xg^{-b}$, length $A_i=A/2^i$ and slope $(u-b)/2^i$. Then $r_i\ge r/2^i\ge2A_i$ and the slope-to-window ratio does not increase. Choose a cap $T=2^{O(\sqrt{\log N})}$ covering all parity stages and repetition on the ideal successful path; a hybrid can couple away errors until that path diverges. The resulting reduction stays at that subexponential **quantum** scale, slower than Shor. It is a state reduction, not a presentation of an exact dihedral hiding oracle. Classical lists of uniformly random $j$ are independent of the shift; a classical sieve on those lists alone is no replacement. [Finite window and qubit checks](../checks/short_log_phase_filter.py).