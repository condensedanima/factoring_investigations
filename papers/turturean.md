# David Turturean: A proof of the Aaronson–Ambainis conjecture

Physical Superintelligence, [arXiv:2611.09773](https://arxiv.org/abs/2611.09773), Nov. 2026 · [PDF](turturean.pdf) · [authors' artifacts](https://github.com/physical-superintelligence/aaronson-ambainis). Credits a PSI research system using a non-public Anthropic model. Neither manuscript nor Lean development was independently audited here.

Theorem 1.1: if $f:\{-1,1\}^m\to[-1,1]$ has degree at most $d\ge1$, some variable has influence at least $c\operatorname{Var}(f)^{5/2}/d^6$, with the paper's influence convention and the uniform measure on the Boolean cube. Corollary 1.2 gives the bounded-polynomial form of the Aaronson–Ambainis conjecture. This is a direct, public AI-assisted theorem about a question motivated by quantum advantage.

The [companion exposition](aaronson-ambainis-exposition.md) derives classical approximation of a quantum decision algorithm's acceptance probability on most oracle tables in query complexity. It gives neither efficient uniform classical preprocessing nor a worst-case guarantee on arithmetic tables. An arbitrary exceptional set of small measure can still contain the whole structured family of interest. Contrast [Raz–Tal's specially chosen separating oracle](raz-tal.md).
