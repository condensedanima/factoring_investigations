---
id: complementary-cubic-point-from-input-factor
title: One divisor of the input constructs a point on the original complementary smooth cubic without further integer factoring
kind: theorem
status: proved
quantifier: "every complementary Shanks trial for N=sr of the original eight- or nine-variable construction, with either one input factor or an explicit prime-to-three Chow cycle given"
assumes: []
depends_on: [smooth-cubic-point-search-factoring, cubic-chow-cycle-factor-extraction, shanks-single-root-global-point]
superseded_by: null
tags: [cubic-hypersurfaces, explicit-isomorphism, point-construction, factoring, zero-cycles]
---

For the **already chosen** eight- or nine-variable form of [[smooth-cubic-point-search-factoring]], a divisor of $N$ suffices to **compute**, not just bound the length of, a rational point in expected polynomial bit time on every complementary trial. No oracle factors any Shanks discriminant or auxiliary integer, and no smoothing coefficient is changed. Combined with [[cubic-chow-cycle-factor-extraction]], this converts any supplied effective rational zero-cycle of degree prime to three on these forms into an actual rational point in expected polynomial time in its representation. It does not find the first such witness from the original public input.

Write $K$ for the field split at $s$ and $L$ for the field split at $r$; the supplied factor lets us label these by finite-field polynomial factorization. The two power-basis discriminants are $D_K^2,D_L^2$ with coprime $D_K,D_L$, both prime to $N$. Sample a prime $u>N$ while keeping unit certificates $h_K,h_L$ such that
\[
 u\equiv s^{-1}h_K^3\pmod{D_K^6},\qquad u\equiv r h_L^3\pmod{D_L^6}.
\]
These two congruences define a coset of the cube subgroup for the product modulus; resample both units and an integer in the resulting CRT class until it is prime. The same unconditional Thorner–Zaman bound and exceptional-real-character sign argument as in [[planted-smooth-cubic-surface-factoring]] give expected polynomial complexity. The characters of $K,L$ are trivial on $u$ by congruence and splitting of $s,r$, so $u$ splits in both fields.

In $K$ use target $a_K=su$ with cube certificate $h_K\bmod D_K^6$; in $L$ use $a_L=ru^2$ with certificate $r h_L^2\bmod D_L^6$. All the primes supporting these two targets are now individually known. For each choose scalar roots of the corresponding Shanks polynomial by finite-field factoring, lift at repeated powers, and combine by CRT. The two instances meet the hypotheses of [[shanks-single-root-global-point]], including the $D^6$ version at 3. The algorithm returns $\alpha,\beta$ with $\mathrm{Nm}_K\alpha=su$ and $\mathrm{Nm}_L\beta=ru^2$. Then
\[
                           (X,Y,Z)=(\alpha,u/\beta,0)
\]
works: $N\mathrm{Nm}_L(u/\beta)=sr\,u^3/(ru^2)=su$, and the actual smoothing vanishes on $Z=0$. Deterministic extraction from a point gives the reverse instance-level conversion. The old height bound alone did not perform this computation.

[Exact end-to-end check](../checks/shanks_local_patch_points.py) on $N=187$ with $s=11$ not itself a local norm at 7: two lattice splittings return a primitive point on the shared section of both smoothings.

In fact the same algorithm, given the input factorization, finds a point on **every soluble retained Shanks trial** of the original construction. If one $p\mid N$ is inert in both fields, primitivity fails by the successive norm reductions modulo $p,p^2,p^3$, also with the two-coordinate $Z$ block. Otherwise partition $N=A B$ by allocating each prime to a field in which it splits, with $A$ supported on $K$-split primes and $B$ on $L$-split primes. Empty supports are allowed. Replace $s,r$ above by $A,B$: the cube-coset prime gives norms $Au,Bu^2$ and the same point. Thus solubility here has the exact criterion “every prime of $N$ splits in at least one of the two fields”; the algorithm does not assume the auxiliary ramified primes of either field are known.
