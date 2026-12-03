# Raz and Tal: Oracle Separation of BQP and PH

Ran Raz and Avishay Tal. [ECCC TR18-107](https://eccc.weizmann.ac.il/report/2018/107/), [STOC 2019 PDF as archived](raz-tal.pdf), [JACM version](https://doi.org/10.1145/3530258).

In the archived STOC paper, Corollary 1.4 gives a black-box separation of promise classes; Corollary 1.5 constructs an oracle $O$ for which $\mathrm{BQP}^O\not\subseteq\mathrm{PH}^O$, and in particular $\mathrm{BQP}^O\ne\mathrm P^O$. These are theorems, but their oracle cannot be discarded. They rule out a simulation valid unchanged relative to every oracle, not a classical algorithm that inspects the bits and arithmetic description of an integer. The argument does not give a lower bound for classical factoring.
