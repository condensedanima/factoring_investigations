#!/usr/bin/env python3
"""Exact model of Coppersmith's shared-rational-sieve amortisation.

Run: python3 checks/beyond_multiple_sieve.py   (CPython 3.14.8, standard library)

Units of H throughout, L[t] = exp((t+o(1))H).  d = delta D^(1/3), box side L[sigma], norm sizes
log X_r = W/delta, log X_a = (1/delta + delta sigma) W, so one point is L[r]-likely rational smooth
and one (point, polynomial) L[b]-likely algebraic smooth:
    r = 1/(3 delta beta),      b = (sigma delta + 1/delta)/(3 bp).
L[eta] polynomials share the rational sieve.  Algebraic columns: D = bp + eta.  Work and supply:
    C  = max(2 sigma, 2 D, D + b + max(0, r - eta)),       (sieve, linear algebra, tests per relation)
    2 sigma >= D + r + b - eta.                            (relations from the box and the pool)
At the optimum 2 sigma = 2 D = C and beta = D, hence r = 2/(3 delta C).  Maximising
(C/2 - eta)(C/2 - max(0, r - eta)) over eta gives eta = r/2 and the feasibility test
    F(C, delta) := 3 (C/2 - r/2)^2 - C delta/2 - 1/delta >= 0.
The same routine with eta forced to 0 is the one-polynomial model.
"""
from math import sqrt

COP = ((92 + 26 * sqrt(13)) / 27) ** (1 / 3)
GNFS = (64 / 9) ** (1 / 3)


def slack(C, delta, amortise=True):
    """Slack of the binding inequality at total cost C, degree coefficient delta."""
    D = C / 2                                   # columns, = beta = sigma
    r = 1.0 / (3.0 * delta * D)
    b = (D * delta + 1.0 / delta) / (3.0 * D)
    if not amortise:
        return D - r - b                        # need D >= r + b
    return 3.0 * (D - r / 2) ** 2 - (D * delta + 1.0 / delta)


def best(C, amortise=True):
    """(largest slack, attaining delta); the slack is unimodal in delta."""
    bestd, bestv = None, None
    lo, hi, n = 0.4, 6.0, 56
    for _ in range(40):                         # coarse grid, then zoom
        step = (hi - lo) / n
        vals = [(slack(C, lo + i * step, amortise), lo + i * step) for i in range(n + 1)]
        bestv, bestd = max(vals)
        lo, hi = max(0.05, bestd - step), bestd + step
    return bestv, bestd


def infimum(amortise=True):
    lo, hi = 1.0, 2.5
    for _ in range(80):
        mid = (lo + hi) / 2
        if best(mid, amortise)[0] >= 0.0:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    c_single, c_multi = infimum(False), infimum(True)
    print(f"one polynomial : model {c_single:.12f}  GNFS (64/9)^(1/3) {GNFS:.12f}  diff {c_single - GNFS:+.1e}")
    print(f"shared sieve   : model {c_multi:.12f}  printed ((92+26sqrt13)/27)^(1/3) {COP:.12f}  diff {c_multi - COP:+.1e}")
    for name, C, am in (("one polynomial", c_single, False), ("shared sieve", c_multi, True)):
        s, delta = best(C, am)
        D = C / 2
        r = 1.0 / (3.0 * delta * D)
        eta = r / 2 if am else 0.0
        bp = D - eta
        b = (D * delta + 1.0 / delta) / (3.0 * bp)
        print(f"  [{name}] delta={delta:.6f} D=sigma={D:.6f} eta={eta:.6f} bp={bp:.6f} "
              f"r={r:.6f} b={b:.6f} tests=D+b+(r-eta)^+={D + b + max(0.0, r - eta):.6f}")
    # Sensitivity to the linear-algebra charge cLA (cost L[cLA*D]): coarse-to-fine grid over (D, delta, eta).
    # C = max(2 sigma, cLA*D, D + b + (r-eta)^+),  2 sigma >= D + r + b - eta,  beta = D, bp = D - eta.
    for cla in (2.0, 1.5, 1.0):
        print(f"linear algebra L[{cla:g} D]: infimum ~ {scan(cla):.6f}")


def cost_at(D, delta, eta, cla):
    bp = D - eta
    if bp <= 0.02:
        return 99.0
    r = 1.0 / (3.0 * delta * D)
    sig = 0.0                                   # smallest sigma with 2 sigma >= D + r + b(sigma) - eta
    for _ in range(300):
        b = (sig * delta + 1.0 / delta) / (3.0 * bp)
        nxt = (D + r + b - eta) / 2.0
        if abs(nxt - sig) < 1e-12:
            sig = nxt
            break
        sig = nxt
    b = (sig * delta + 1.0 / delta) / (3.0 * bp)
    return max(2.0 * sig, cla * D, D + b + max(0.0, r - eta))


def scan(cla):
    box = [(0.3, 1.3), (0.4, 5.0), (0.0, 1.0)]   # ranges of D, delta and eta/D
    for _ in range(22):
        nD, nd, ne = 28, 28, 14
        bestv, bestp = 99.0, None
        for i in range(nD + 1):
            D = box[0][0] + (box[0][1] - box[0][0]) * i / nD
            for j in range(nd + 1):
                delta = box[1][0] + (box[1][1] - box[1][0]) * j / nd
                for k in range(ne + 1):
                    eta = (box[2][0] + (box[2][1] - box[2][0]) * k / ne) * D
                    c = cost_at(D, delta, eta, cla)
                    if c < bestv:
                        bestv, bestp = c, (D, delta, eta / D)
        D, delta, f = bestp
        box = [(max(0.05, D - 2 * (box[0][1] - box[0][0]) / nD), D + 2 * (box[0][1] - box[0][0]) / nD),
               (max(0.05, delta - 2 * (box[1][1] - box[1][0]) / nd), delta + 2 * (box[1][1] - box[1][0]) / nd),
               (max(0.0, f - 2 * (box[2][1] - box[2][0]) / ne), min(1.0, f + 2 * (box[2][1] - box[2][0]) / ne))]
    return bestv

if __name__ == "__main__":
    main()
