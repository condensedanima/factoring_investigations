#!/usr/bin/env python3
"""Finite rational margins for log/2026-12-06-one-root-optimization.md.

CPython 3.9+, standard library, assertions enabled. Expected final line:
    All one-coordinate schedule comparisons passed.
This checks coefficients; it does not test GRH or factor an input.
"""
from fractions import Fraction as F


def require_lt(label, value, upper):
    if not value < F(upper):
        raise AssertionError((label, value, upper))


def require_gt(label, value, lower):
    if not value > F(lower):
        raise AssertionError((label, value, lower))


# A = (8/9)^(1/3), delta_u = 3^(1/3), C_gnfs = 2A.
Alo, Ahi = F('.961499'), F('.961500')
Ulo, Uhi = F('1.442249'), F('1.442250')
assert Alo**3 < F(8, 9) < Ahi**3
assert Ulo**3 < 3 < Uhi**3
assert (F('1.9229995') - F('0.00000001'))**3 > F(64, 9)

D, X, a, theta, R = F('.82'), F('.71'), F('.501'), F('1.22'), 1000
kappa, q, u = X/D, X/3, a/theta
alpha, gamma = F('.7071'), F('1.415')
h, h1, hU = F('.970'), F('.623'), F('1.372')
eps, mu, eps_E = F('1e-6'), F(1, 32), F('1e-6')
rho0 = 1/(3*D**2*R)
eta0 = (1+a/kappa)/D**3
eta, eta_E, eta_P = eta0+eps, eta0-eps, D**-3+eps
assert 2*kappa > 1 and a < 1 and a/(2*kappa) < 1 and 2*X < Ulo
assert gamma > alpha+1/(2*alpha)+4*eps_E
assert 3*X*h**2 > gamma**2 and 3*X*h1**2 > gamma**2*u
assert 3*X*hU**2 > F('2.001')**2

# Outward enclosures for the printed A.1 definitions; no floating point.
num_lo = Alo/D + eta*D/(3*Ahi) + rho0 + mu + 5*eps
num_hi = Ahi/D + eta*D/(3*Alo) + rho0 + mu + 5*eps
wlo, whi = num_lo/(2*Ahi/D-F(1, 3)), num_hi/(2*Alo/D-F(1, 3))
assert F('1.0031') < wlo <= whi < F('1.0033')
theta_lo, theta_hi = wlo+eta*D/Ahi+eps, whi+eta*D/Alo+eps
aL_lo, aL_hi = theta_lo/3+eps, theta_hi/3+eps
dL_hi = aL_hi+rho0+eps
aH = theta/3+eps
sI, sT = (1+a*u/(2*kappa))/(3*D*R), (1+(a-u)/(2*kappa))/(3*D*R)
dH = aH+max(sI, sT)/D+eps
require_lt('main low raw and algebraic', D*dL_hi, '.943')
require_lt('main high algebraic', D*aH+h1, '.957')
require_lt('main high raw', D*dH, '.335')
require_gt('high width guard', 2*a-2*u-u*u, '.012')
require_lt('main source averaged denominator', (17*u+15*(1-a))/(64*kappa)-F(15,32), '-.207')
require_lt('main internal progression', (33-15*a)*u/(64*kappa)-F(15,32), '-.279')
require_lt('main C.3 scalar coefficient', (33*eta_P-15*(eta_E+wlo*Alo/D))/32, '-.023')
require_gt('main divided endpoint', eta_E-eta_P, 1)
assert (2*wlo-1)*Alo/D - aL_hi-rho0 > F('.03')
assert (2*wlo-1)*Alo/D > rho0 and Alo > max(D*rho0, sI, sT)
assert wlo > 1 and wlo*Alo > D*rho0
# theta_L = w + eta*delta/A + eps gives strict contraction above A.
assert wlo*(theta_lo-1)*Alo/D > eta

r, m, T = F(1, 10), 16, F(7, 8)
S2 = sum(j*j for j in range(1, m+1))
z = [(1-r)*j*j/S2 for j in range(1, m+1)]
t = [T*j/m for j in range(1, m+1)]
rho = [tj*tj for tj in t]
loss = [q*zj/rj for zj, rj in zip(z, rho)]
assert sum(z)+r == 1 and len(set(loss)) == 1
supply = sum(loss)+q*r
screen = max(h*tj + sum(loss[i:]) + q*r for i, tj in enumerate(t))
require_lt('root supply', supply, '.786')
require_lt('root screen', screen, '.921')
assert (F('.761')-q*r)**3 > 2**3*r/2  # coefficient 2 on smaller inputs
for b in rho:
    level = 0
    while b < u**(level+1):
        level += 1
    assert u**(level+1) < b < u**level
    assert b != a*u**level
assert 1 < 2*a and a > u

# Uniform auxiliary margins for Delta=epsilon/3, tau=epsilon/1000,
# grid=tau/100, 0<epsilon<=1/1000. d=delta_u; Daux<2d.
bigdelta, tau, grid = F(1, 3), F(1, 1000), F(1, 100000)
ecap = F(1, 1000)
assert 3*(bigdelta-tau)*ecap < Ulo/2
assert F(3,2)*bigdelta-F(5,2)*tau > 3*grid
assert 3*Alo*(bigdelta-tau) > 2*Uhi*grid
assert Uhi*grid/(3*Alo) < tau/2
assert 3*tau+4*Uhi*tau+bigdelta < 1    # all pivot reserves
assert (6+4*D)*tau < 1                 # expanded products and solve
# At the auxiliary source Daux-d/2 >= d. Bound T0 from above;
# also bound it from below using Daux<2d.
T0hi = (1/Ulo + Uhi*(R+Ahi+(bigdelta+tau)*ecap)/2)/Ulo + grid*ecap
T0lo = (1/Uhi+Ulo*R/2)/(F(3,2)*Uhi)
assert T0lo > Ahi and T0hi < 3*R/4
assert Ulo**2*Alo > F('1.99')
# Extremal per-row margins cover b_* = A+tau and E = 4 delta tau.
assert F('.957')+(1+4*D)*tau*ecap < Alo
assert hU+4*D*tau*ecap < 2*Alo
assert Uhi/3+2*tau*ecap < 2*Alo and D/3+4*D*tau*ecap < 2*Alo

# Private/main interface only; no claim here about changed public pivots.
A_alt = F('.92')
w_alt = (A_alt/D+eta*D/(3*A_alt)+rho0+mu+5*eps)/(2*A_alt/D-F(1, 3))
theta_alt = w_alt+eta*D/A_alt+eps
dL_alt = theta_alt/3+eps+rho0+eps
assert F('1.0490') < w_alt < F('1.0492')
assert D*dL_alt < F('.985')
assert (33*eta_P-15*(eta_E+w_alt*A_alt/D))/32 < F('-.023')

print('Root inverse supply:', supply)
print('Maximum screen visit charge:', screen)
print('Main raw/recognition per row: low < .943, high raw < .335, high recognition < .957.')
print('Explicit total: (64/9)^(1/3) + 10^-8 < 1.9229995.')
print('All one-coordinate schedule comparisons passed.')
