---
id: first-native-layer-quadratic-residuosity
title: One unpeeled native Fourier readout on marked mixed tori is equivalent to quadratic residuosity
kind: theorem
status: proved
quantifier: "every sufficiently large semiprime N=pq with p=1 and q=3 mod 4, in either size order; first call on the marked family defined below"
assumes: []
depends_on: [native-bit-genus-calibration, one-native-bit-short-log-calibration, common-scale-short-log-sampling]
superseded_by: null
tags: [quadratic-residuosity, genus, native-bit, self-reduction, Ekerå-Håstad]
---

**Experiment and scope.** Let $H$ be the Jacobi-positive subgroup of $(\mathbb Z/N)^\times$, $K$ its subgroup of squares modulo $N$, and $g(u)=(u/p)=(u/q)$ on $H$. Here $p\equiv1$, $q\equiv3\bmod4$ and $[H:K]=2$. Put $E=(N-1)/2$, $\Delta=(q-p)/2$ and $R=\max(p,q)$. The public input includes $u,\eta\in H$ and $D_1=-u,D_2=-u\eta\bmod N$. In each norm-one torus use a tuple $w_i$ of eight elements; the work arithmetic is coordinatewise. Given a dyadic $Q\ge 32$, set

$$G=(w_1,w_2),\qquad X=G^Q(w_1^E,w_2^{-E}),\qquad M=2Q.$$

Use the known-odd-parity, single-shear Ekerå–Håstad experiment from [[one-native-bit-short-log-calibration]], with $B=2^{\lceil(\log_2 M)/2\rceil}$, $A=MB$, seven shots, and bin width $H_0=2^{18}$. Read work, the common-scale primary orbit, the binned secondary words and bit 1 of the first *native primary word*. The promise is $g(\eta)=-1$, $Q>|\Delta|$, $\operatorname{ord}(G)\ge A$ and $Q$ above an absolute constant large enough for the cited fixed-rank decoder. On this family, a uniform classical sampler for this one readout to TV $1/100$ decides quadratic residuosity on $N$ in randomized polynomial time. Conversely QR decision, used on the same modulus, gives such a sampler. No call on a squared base or peeled logarithm is needed. The family allows public arbitrary $u,\eta$; an oracle restricted to the old small-prime list alone is **not** claimed to decide QR.

**QR to sampler.** The torus of $D_1$ has local signs $(g(u),-g(u))$ and $D_2$ has their negatives. Half the product of its two even local orders is $E-g(u)\Delta$ on the first torus and $E+g(u)\Delta$ on the second. The actual centered log is therefore $Q+g(u)\Delta$ in $[0,M)$. By [[native-bit-genus-calibration]] its residue modulo four is $g(u)E\bmod4$. One QR decision on $u$ selects the correct blind candidate of [[one-native-bit-short-log-calibration]]. The TV bound $7[4+8(1+\log H_0)]/H_0$ is below $1/100$; a bounded-error decision can be amplified within the remaining margin. No order, factor or shot selected after the fact is used.

**Sampler to QR.** Generate $\eta$ uniformly in $H$ by Jacobi rejection. With probability $1/2$ it is in the nonprincipal coset. Try a fixed number (say 12) independently, and try all dyadic $Q$ from the absolute lower cutoff through the first dyadic above $N$. There is a $Q>|\Delta|$ of size $O(R)$ also above the cutoff. On all sufficiently large inputs its $MB=O(R^{3/2})$ is below $(R^2-1)/2$. For bounded inputs use division. For each call, sample each of the sixteen torus elements as $z/\bar z$ with $z$ a uniform unit of its quadratic algebra. This is uniform by the split and inert finite-field norm identities. Unit rejection has constant expected cost; any proper gcd encountered can instead terminate the factor/decision problem.

When $g(\eta)=-1$, the two local torus orders at $R$ are $R-1$ and $R+1$ in some order, for **every** $u\in H$. In a cyclic group the chance that eight independent elements all miss the full primary order at a prime $s$ is $s^{-8}$. Thus with probability at least $1-2\sum_{m\ge2}m^{-8}>0.98$, the order of $G$ is at least $(R^2-1)/2$. Conditional on a good tuple, independent samples from the proposed simulator let the fixed-rank native decoder recover bit 1 of the centered log with error at most $1/100$ by majority with erasures. Its parity is odd, so this bit and $E\bmod4$ give $g(u)$. Bound the time of off-promise calls and return an arbitrary sign on failure. For each $(\eta,Q)$ let $F(u)\in[-1,1]$ be the expected output sign of this randomized trial. With high probability our polynomial list includes a classifier having $F(u)g(u)>0.9$ for **every** $u$; bad candidates are unrestricted. It remains to find a useful one without knowing any proper-conductor sign.

**A factor-blind calibration experiment.** For uniform $z$ in the unit group and $x$ uniform in $H$, define

$$c_F=\mathbb E F(z^2)-\mathbb E F(x)=\mathbb E_{x\in H}g(x)F(x).$$

Indeed $z^2$ is exactly uniform in the principal coset $K$, while $x$ is a half-mixture of the two cosets. For *every specified* $b\in H$,

$$\mathbb E F(bz^2)-\mathbb E F(x)=g(b)c_F.$$

Both differences are estimable by independent public calls; the proof needs no class labels to construct those trials. Estimate all candidate calibrations to error $1/10$ with simultaneous probability at least $.99$ by bounded sampling; accept one with estimate $>1/2$. The good candidate passes and every accepted candidate has $c_F>0.4$. New independent estimates of the second difference, to error $1/10$, decide $g(b)$. Jacobi-negative units are nonsquares immediately. This is a randomized polynomial reduction on all mixed semiprimes, with no test for the good $Q$, $\eta$, local order or tuple. An independent distinguisher or oracle for a conditional work label is not assumed.

The two public means are also a quantitative test for any proposed arithmetic score without a native oracle. An inverse-polynomial magnitude $|c_F|$ suffices, with its sign calibrated from the first difference. On ideal classes with the two genera the same algebra gives $c_{1/a}=h(-N)^{-1}\sum_A\gamma(A)/a$ under uniform classes; the previously observed bias under the $1/a$ *tilted* law has a different normalization. This is why the all-class sampler cannot simply be substituted for a labelled classifier. Nothing here decides QR unconditionally or identifies QR with factoring.

[Executable factor-blind calibration and exact controls](../checks/native_qr_calibration.py); [genus-period interface](../log/grh-proof-mechanism-wave.md#one-genus-versus-all-classes).