"""Finite interface certificate for forked-pivot-square-window-factorer.md.

Run: python3 checks/two_tier_profiled_factoring.py (stdlib; CPython 3.9+).
The fixed inputs below check the A=.92 schedule and one marked dependency at
all unit roots, not the existence or frequency of large smooth relations.
Expected final line: All joint schedule and marked-dependence controls passed.
"""
from fractions import Fraction as F
from math import gcd, isqrt


def check_schedule():
    A, U, c, C = map(F, ('.92', '.934', '1.001', '1.922'))
    fork, reserve = F('.075'), F('.0001')
    d, x, a, theta, R = F('.82'), F('.71'), F('.501'), F('1.22'), 1000
    ep = F('1e-6')
    k, u = x/d, a/theta
    rho = 1/(3*d*d*R)
    eta0 = (1+a/k)/d**3
    eta, etaE, etaP = eta0+ep, eta0-ep, d**-3+ep
    w = (A/d + eta*d/(3*A) + rho + F(1, 32) + 5*ep)/(2*A/d-F(1, 3))
    thetaL = w+eta*d/A+ep
    aL, aH = thetaL/3+ep, theta/3+ep
    sI, sT = (1+a*u/(2*k))/(3*d*R), (1+(a-u)/(2*k))/(3*d*R)
    assert F('1.0490') < w < F('1.0492') and 2*k > 1 and 2*a > 1
    assert (2*w-1)*A/d-aL-rho > F('.03')
    assert (thetaL-w)*A/d > eta and w*(thetaL-1)*A/d > eta
    assert A > max(d*rho, sI, sT) and w*A > d*rho
    assert 2*a-2*u-u*u > F('.012') and etaE-etaP > 1
    assert (17*u+15*(1-a))/(64*k)-F(15,32) < F('-.207')
    assert (33-15*a)*u/(64*k)-F(15,32) < F('-.279')
    assert (33*etaP-15*(etaE+w*A/d))/32 < F('-.023')
    assert d*(aL+rho+ep) < F('.985')
    assert d*(aH+max(sI,sT)/d+ep) < F('.335')
    assert d*aH+F('.623') < F('.957')
    q, r = x/3, F(1,10)
    losses = [q*(1-r)*j*j/(1496*(F(7*j,128)**2)) for j in range(1,17)]
    assert sum(losses)+q*r == F(863573,1099560)
    screen = max(F('.970')*F(7*j,128) + sum(losses[j-1:])+q*r for j in range(1,17))
    assert screen == F(20232427,21991200) < F('.921')
    assert (F('.761')-q*r)**3 > 8*r/2
    dl, dh, B = F('1.43'), F('1.44'), A-fork
    assert min(dl,dh) > 2*x
    e0, e1 = (A+c)/2, (U+c)/2
    assert U < c and dl*e0 > 1 and dl**2*e0 > F('1.96')
    loss_r = 1/(3*dl*A)
    b0,b1 = ((1/dl+dl*e)/(3*B) for e in (e0,e1))
    assert c-loss_r-b0 < F('-.06') < 0 < F('.001') < c+fork-loss_r-b1
    assert c-loss_r+fork+F('.00001') < F('.823')
    assert B+fork == A and dh*(A+c)/2 > 1
    costs = dict(pivots=A+c, private=A+screen, main=A+d*(aL+rho+ep),
                 high=A+d*aH+F('.623'), reconstruction=2*A+fork,
                 fork_probe=fork+dl/3, preliminary=F('1.372'))
    assert all(z+reserve < C for z in costs.values()) and C**3 < F(64,9)
    print('A=.92 common schedule:', ', '.join(f'{key}={float(z):.6f}' for key,z in costs.items()))


def isprime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def find_prime_quotient(n, multiplier, lower):
    # Actual prime in the prescribed square coset, plus a root of its quotient.
    # Only a bounded fixture generator; not an algorithm for large inputs.
    roots = {multiplier*t*t % n:t for t in range(1,n) if gcd(t,n) == 1}
    return next((p,roots[p%n]) for p in range(lower+1, lower+3000)
                if p%n != 1 and p%n in roots and isprime(p))


def check_pivots(n, omega):
    g = next(p for p in (2,3,5,7) if n%p)
    p,t = find_prime_quotient(n,g, g)
    q,s = find_prime_quotient(n,g, p)
    h,v = find_prime_quotient(n,p*q, q)
    # Column order: base g, middle p and q, high h. First row private.
    rows = [8, 8|2|4, 2|1, 4|1]
    def dependencies(rs):
        for mask in range(1,1<<len(rs),2):
            val = 0
            for j,row in enumerate(rs):
                if (mask>>j)&1:
                    val ^= row
            if not val:
                yield mask
    assert list(dependencies(rows)) == [15]
    assert not list(dependencies(rows[:-1]))  # a requested middle pivot is indispensable
    assert (g*t*t-p)%n == (g*s*s-q)%n == (p*q*v*v-h)%n == 0
    y = g*t*s*v % n
    assert y*y%n == h%n
    roots = [w for w in range(n) if w*w%n == h%n]
    splits = [gcd(w-y,n) for w in roots]
    assert len(roots) == 2**omega
    assert splits.count(1) == splits.count(n) == 1
    assert all(n%z == 0 for z in splits) and sum(1 < z < n for z in splits) == 2**omega-2
    print(f'N={n}: pivots {h}->{p},{q}->{g}; proper roots {len(roots)-2}/{len(roots)}')


if __name__ == '__main__':
    check_schedule()
    for modulus,omega in ((27,1),(77,2),(45,2),(303,2),(3**3*5*7,3),(3*5*7*11,4)):
        check_pivots(modulus,omega)
    print('All joint schedule and marked-dependence controls passed.')
