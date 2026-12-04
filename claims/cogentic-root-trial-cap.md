---
id: cogentic-root-trial-cap
title: An integer trial cap for Cogentic's randomized root descent
kind: lemma
status: proved
quantifier: "all integers N >= 2 in binary, worst-case expected bit time for complete zero-error factorization"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, randomized, smoothness, cost-bound]
---

# An integer trial cap for Cogentic's randomized root descent

**Statement.** Accept the arithmetic and probability estimates of the [pinned randomized Cogentic manuscript](../papers/cogentic-randomized.md). With its original parameter schedule, change only the cap in Def. 6.1, Step 3. The resulting machine returns the complete factorization on every coin tape and has expected time $L_N[1/3,21/(1-2^{-1/3})]$. This is a change to an upper bound, not a lower bound on the original machine. The original conclusion prints 105, its proof gives 104, and its original hard-cap recurrence already gives $21.1/(1-2^{-1/3})$. The $1/3$ exponent and all smoothness inputs are unchanged.

**Probability before rounding.** Set $\Lambda=(\ln N)^{1/3}(\ln\ln N)^{2/3}$, $b_Q=\lceil\log_2(Q_0+1)\rceil$, $H=(4r_0b_Q)^{2r_0}$. The new cap is the integer $512R_{\rm tot}H$. By Def. 2.7 and Lemma 2.8, $r_0\sim(3/2)(\ln N/\ln\ln N)^{1/3}$ and $\ln Q_0\sim(1/3)(\ln N)^{2/3}(\ln\ln N)^{1/3}$. Thus $\ln(4r_0 b_Q)=\ln\ln N+O(1)$ and $\ln H=(3+o(1))\Lambda$. The cap is computable using integers of polynomial bit length.

Condition on the good setup and a unit draw as in pp. 47–48. Before their last rounding, Prop. 2.3(2) gives a good-ratio probability at least $(4r_0\ln Q_0)^{-2r_0}/8-N^{-1/2+o(1)}$. Since $b_Q\ge\ln Q_0$, the probability is at least $1/(16H)$ eventually. Conditional on this ratio, the probability that the root descents all succeed or a split occurs is at least $3/4$ by Lemma 4.6(2) and the union bound. Count a direct split as success in the hypothetical full sequence. Each independent trial there succeeds with probability at least $1/(32H)$. The mean of a full cap is at least $16R_{\rm tot}$, and the variance is at most the mean: the probability of fewer than $R_{\rm tot}$ successes is at most $16/(225R_{\rm tot})$. Treat a first nonunit separately, exactly as in the manuscript: if it is reached, its gcd already splits, and if enough rows were collected earlier, Lemma 5.3 applies to those rows. The modified cap has $\ln M_{\rm cap}=(21+o(1))\Lambda$ since $R_{\rm tot}$ has coefficient 18. The probability of any capped uniform-draw timeout remains $o(1)$. The same independent phase argument gives success probability $>1/3$ on all sufficiently large valid inputs. No new decision sees a sealed root. The original verified trial-division thread ensures deterministic termination, including all finite exceptional inputs.

**Cost.** Let $a$ be the coefficient of the cap and assume the inductive time constant is $C$. The root calls on arguments $\le\sqrt N/2$ cost coefficient at most $a+2^{-1/3} C$. The descent calls on arguments $\le N^{1/10}$ cost at most $a+2.05+10^{-1/3}C$: node counts $\exp((\ln\ln N)^2)$, multiplicative $2r_0$ and polynomial factors have coefficient zero. Setup is at most 37, dense elimination at most 55, and certified square roots at most 38, by pp. 48–49. For every fixed $C>a/(1-2^{-1/3})$, with $a=21$ or $21.1$, *all* these coefficients are strictly below $C$. Apply the source's strong induction: the strict gap absorbs constant expected phases and $O(\log N)$ worklist items, uniformly in the smaller arguments. Increasing the base-case constant takes care of finite inputs. Taking the limsup first, then the infimum of these fixed $C$, gives the stated coefficients. This does not assume cancellation at the fixed point. The original dense implementation and its published workspace upper bound still apply with the changed cap. This is not a claim of the best known expected-time coefficient.
