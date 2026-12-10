"""Exact leading-cost arithmetic for log/2026-12-06-profiled-square-root.md.

Run with python3 checks/profiled_square_root.py, assertions enabled. Standard
library only. Inputs are Table 4 of the pinned KeyBreak Part III. This is an
arithmetic certificate, not a simulation of primes, rows, or factorizations.
"""

from fractions import Fraction as F
from math import isqrt


def upper_sqrt(z):
    scale = 10**32
    return F(isqrt(z.numerator * scale**2 // z.denominator) + 1, scale)


def upper_six(z):
    k = -(-z.numerator * 10**6 // z.denominator)
    return f"{k // 10**6}.{k % 10**6:06d}"


A = F("0.8505916474054201826709022")
delta = F("1.0145263710679177180882196")
kappa = F("0.6035533905932737622004222")
gamma = F("1.414213562373095048801689")
t1 = F("0.7562106993250328657945266")
c0 = F("1.94313652379892375901")
a = F(1, 2) + F(1, 10**24)
u = a / F("1.35")
q = delta * kappa / 3
h = upper_sqrt(gamma**2 / (3 * delta * kappa))
t_first, t_second = t1 / 2, 7 * t1 / 8
rho = (t_first**2, t_second**2, F(1))
mass = (F(3, 20), F(3, 5), F(1, 4))
assert sum(mass) == 1

# The finite dyadic windows near each cutoff stay in their high source
# box and do not meet its denominator interval, including after rounding.
for end, i in zip(rho, (1, 0, 0)):
    start = F(99, 100) * end
    assert u ** (i + 1) < start <= end <= u**i
    assert end < a * u**i or a * u**i < start
assert all(left < F(99, 100) * right for left, right in zip(rho, rho[1:]))

loss = tuple(q * z / y for z, y in zip(mass, rho))
# The exact solver on a reached residual has coefficient c0/2:
# residual <= 16 (sqrt(N))^(1/4), and (1/8)^(1/3) = 1/2.
charges = {
    "raw proposals": sum(loss),
    "first screen": sum(loss) + h * t_first,
    "second screen": sum(loss[1:]) + h * t_second,
    "recursive lists": loss[-1] + c0 / 2,
}
private = max(charges.values())
assert private < F("1.024") and A + private < F("1.875")
for name, cost in charges.items():
    print(f"{name}: <= {upper_six(cost)}")
print(f"private including row count: <= {upper_six(A + private)}")

# C^3 >= 64/9 is imposed by the unchanged auxiliary terminal conditions.
lo, hi = F("1.92299942"), F("1.92299943")
assert lo**3 < F(64, 9) < hi**3
assert F("1.943136523798923759") - hi > F("0.02013709")
