"""Finite controls for the pooled-intensity packet obstruction; Python stdlib only."""
from cmath import exp
from collections import defaultdict
from itertools import combinations
from math import gcd, sqrt, tau
from platform import python_version


def roots(n):
    return [exp(1j * tau * x / n) for x in range(n)]


def factors_in_differences(n, *sets):
    return sorted({d for s in sets for x, y in combinations({v % n for v in s}, 2)
                   if 1 < (d := gcd(x - y, n)) < n})


def graph_control(r, b):
    n = r * b
    z = roots(n)
    f = 4 * b * pow(b, -1, r) % n  # Known factors in this check only.
    units = [t for t in range(n) if gcd(t, n) == 1]
    # A = 3 - X^4 + 2X^8, B = 2 + X^4. Coefficients of A - B(2+Y+Y^-1):
    edges = {(0, 0): -1, (4, 0): -3, (8, 0): 2,
             (0, 1): -2, (0, -1): -2, (4, 1): -1, (4, -1): -1}
    rows, cols = defaultdict(int), defaultdict(int)
    for (a, k), v in edges.items():
        rows[a % n] += v
        cols[(a + 4 * k) % n] += v
    assert not factors_in_differences(n, rows, cols)
    predicted = (n * sum(v*v for v in edges.values()) - b * sum(v*v for v in rows.values())
                 - r * sum(v*v for v in cols.values()) + sum(edges.values())**2)
    observed = 0.0
    for t in units:
        x4 = z[4*t % n]
        F = 2 + 2 * z[f*t % n].real
        observed += abs(3 - x4 + 2*x4*x4 - (2 + x4)*F)**2
    assert abs(observed - predicted) < 1e-9

    # Exact evaluator with individually unit slopes; pairwise differences expose both primes.
    a, den = {1, 1+f, 1-f}, {1}
    assert all(gcd(v, n) == 1 for v in a | den)
    ds = factors_in_differences(n, a | den, a | den | {1-4, 1+4})
    assert set(ds) == {r, b}
    assert all(abs((z[t] + sum(z[v*t % n] for v in a)) / z[t] - (2 + 2*z[f*t % n].real)) < 1e-12
               for t in units)
    print(f"r={r} b={b} f={f} units={len(units)} graph_energy_sum={predicted} exact_ratio_gcds={ds}")


def reciprocal_control(r, b):
    n = r*b
    z = roots(n)
    units = [t for t in range(n) if gcd(t, n) == 1]
    inv = {t: pow(t, -1, n) for t in units}

    def leg(t, p):
        return 1 if pow(t, (p-1)//2, p) == 1 else -1

    J = {t: leg(t, r)*leg(t, b) for t in units}
    peak = max(abs(sum(J[t]**e * z[(h*t + c*inv[t]) % n] for t in units)) / n
               for c, e in [(0, 1), (1, 0), (1, 1)] for h in range(n))
    assert peak <= 4/sqrt(n) + 1e-12

    # Q_t(x) = t(3x^2+4x+5) + 10x+7; nonzero inverse-scale term after completing the square.
    a = (5 - 16*pow(12, -1, n)) % n
    d = (7 - 40*pow(6, -1, n)) % n
    c = -100*pow(12, -1, n) % n
    const = z[d] * sum(z[3*x*x % n] for x in range(n))
    for t in units:
        direct = sum(z[(t*(3*x*x+4*x+5) + 10*x+7) % n] for x in range(n))
        assert abs(direct - const*J[t]*z[(a*t+c*inv[t]) % n]) < 1e-11
    print(f"N={n} cross_peak={peak:.6f} bound={4/sqrt(n):.6f} Gaussian_(a,d,c)={(a,d,c)}")


if __name__ == "__main__":
    print("Python", python_version())
    graph_control(7, 11)
    graph_control(11, 7)
    reciprocal_control(7, 11)
    n, f = 15, 10  # r=3 split, b=5 inert: the unit-scale tone is constant.
    z = roots(n)
    assert all(abs(2 + 2*z[f*t % n].real - 1) < 1e-12 for t in range(n) if gcd(t, n) == 1)
    print("r=3 b=5 all 8 unit values equal 1")
