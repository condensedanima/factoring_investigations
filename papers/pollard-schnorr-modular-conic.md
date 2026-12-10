# Pollard–Schnorr: one binary norm modulo an unfactored integer

J. M. Pollard and C. P. Schnorr, [*An efficient solution of the congruence* $x^2+ky^2=m\pmod n$](https://doi.org/10.1109/TIT.1987.1057350), IEEE Transactions on Information Theory 33 (1987), 702–709. [Local PDF](pollard-schnorr-modular-conic.pdf).

Theorem 2 (printed p. 705) gives the randomized solution and expected arithmetic-operation bound under GRH for $(km,n)=1$, on $O(\log n)$-bit integers. Section VI on the same page explains how reducing a two-dimensional positive lattice norm decreases the integer cofactor. This computes a solution of one nonsingular affine conic without a factorization. It does not invert the unary map $x\mapsto x^2$, and the theorem does not specify a uniform distribution on its solutions.

[Adleman–Estes–McCurley](https://doi.org/10.1090/S0025-5718-1987-0866095-8), *Math. Comp.* 48 (1987), 17–28, gives unconditional expected polynomial time in the unit case on odd moduli. The conic in [[spanning-relative-norm-parity]] has $k=-b$, $m=c$, with $2bc$ a unit. Its exact uniformity comes from subsequent multiplication by a uniformly sampled norm-one element. See the [coupled-norm proof](../log/2026-12-06-prime-center-descent.md) for the distinction between the old binary solve and the additional simultaneous constraints.
