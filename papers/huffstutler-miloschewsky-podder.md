# Huffstutler, Miloschewsky and Podder: A short proof of the Aaronson–Ambainis Conjecture via the completion framework

Thomas Huffstutler, David Miloschewsky and Supartha Podder, [arXiv:2611.12795](https://arxiv.org/abs/2611.12795), Nov. 9, 2026 · [PDF](huffstutler-miloschewsky-podder.pdf).

Theorem 2 and the paragraph following it: if a partial Boolean function has nonempty domain of density $\delta$ in the cube and quantum query complexity $Q$, there is a deterministic decision tree using $O(Q^6/(\epsilon\delta)^2)$ queries that agrees on at least a $1-\epsilon$ fraction of its domain. The paper gives a self-contained proof of the certificate inequality it uses from [Turturean](turturean.md).

This exposes two costs of applying the theorem to a structured oracle promise: small $\delta$ makes even the query bound large, and the decision tree need not be constructible in classical polynomial *time*. For a computation on an ordinary $n$-bit integer, simply reading every input bit takes only $n$ queries; the hard question is what one can compute afterward.
