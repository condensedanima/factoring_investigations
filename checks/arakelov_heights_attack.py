#!/usr/bin/env python3
"""Finite Arakelov controls. Run: python3 checks/arakelov_heights_attack.py

Requires cypari2 / PARI. The period traces and factor recovery take public N;
known primes check the result, not the class enumeration. The last checks use
PARI class polynomials and class groups as independent small-input references.
"""

from importlib.metadata import version
from math import gcd, isqrt
import platform

from cypari2 import Pari

P = Pari()
P.allocatemem(96000000, silent=True)
P.set_real_precision(68)
P("cmconst=log(4*Pi)/2")
P("""cmterm(f)={my(g=Vec(qfbred(f)),z=(-g[2]+sqrt(g[2]^2-4*g[1]*g[3]))/(2*g[1]),y=imag(z));
  -log(y)/2+Pi*y/6-2*log(abs(eta(z)))-cmconst}""")
P("""fiber(a,v,n,m)={my(u); sum(k=0,m-1,u=v+a*k;
  cmterm(Qfb(n*a*m^2,-2*n*m*u,(n*u^2+1)/a)))/m}""")
P("""hurwitz(d)={my(f=-d,l0=-sum(a=1,f,a*kronecker(d,a))/f);
  -log(f)+sum(a=1,f,kronecker(d,a)*lngamma(a/f))/l0}""")
# Reduce each point before evaluating eta. The raw Euler product near the
# cusp suffers catastrophic cancellation already at the 1147-point trace.
P("""horosum(n)={n*log(n)/4+Pi/12
  -sum(a=0,n-1,cmterm(Qfb(n^2,-2*n*a,a^2+1))+cmconst)/2}""")
P("""horodiv(n)={sumdiv(n,d,moebius(d)*sigma(n/d)*log(eta(d*I)))}""")
P("""prony(s,k)={my(b=matrix(k,k,i,j,s[i+j]),v=vector(k,i,-s[i])~);
  round(matsolve(b,v))}""")
TOL = P("1.e-49")


def ln(n):
    return P(f"log({n})")


def close(a, b):
    error = abs(a - b)
    assert error < TOL, (a, b, error)


def reduced_forms(d):
    """Literal primitive reduced forms; ties select one proper class."""
    for a in range(1, isqrt((-d) // 3) + 1):
        for b in range(-a + ((a + d) % 2), a + 1, 2):
            c, rem = divmod(b * b - d, 4 * a)
            if rem or c < a or ((c == a or abs(b) == a) and b < 0):
                continue
            if gcd(a, gcd(b, c)) == 1:
                yield a, b, c


def height(d):
    forms = list(reduced_forms(d))
    return sum(P(f"cmterm(Qfb({a},{b},{c}))") for a, b, c in forms) / len(forms)


def orientation(form, n):
    a, b, c = form
    # Change the leading vector to (1,t). At each odd ramified prime just
    # one projective line is forbidden, so the three choices cover p*q.
    for t in range(3):
        A, B = a + b * t + c * t * t, b + 2 * c * t
        if gcd(A, n) == 1:
            assert gcd(B // 2, A) == 1
            return A, pow(B // 2, -1, A)
    raise AssertionError("not an odd squarefree semiprime")


def ramified_heights(n):
    forms = list(reduced_forms(-4 * n))
    oriented = [orientation(f, n) for f in forms]
    heights = [sum(P(f"fiber({a},{v},{n},{m})") for a, v in oriented) / len(forms)
               for m in (1, n, n * n)]
    close(heights[0], height(-4 * n))
    for j in (1, 2):
        assert int(P.qfbclassno(-4 * n ** (2 * j + 1))) == len(forms) * n**j
    return heights, len(forms)


def split_sum(n, s):
    d = s * s - 4 * n
    g = isqrt(d)
    assert g * g == d and (s - g) % 2 == 0
    p, q = (s - g) // 2, (s + g) // 2
    assert 1 < p < q and p * q == n
    return p, q


def ramified_control(n, expected):
    hs, h = ramified_heights(n)
    log_n = ln(n)
    sn = [log_n, *(log_n - 2 * (hs[j] - hs[j-1]) for j in (1, 2))]
    for j in (1, 2):
        close(sn[j], sum(ln(r) / r**j for r in expected))
    total = (n * sn[2] + sn[0]) / sn[1]
    close(total, sum(expected))
    got = split_sum(n, int(total.round()))
    assert got == expected
    print(f"ramified N={n}: packet sizes {h},{h*n},{h*n*n}; "
          f"h0,h1,h2={','.join(f'{float(x):.12f}' for x in hs)}; split={got}")


def field_control(n):
    dk = -n if n % 4 == 3 else -4 * n
    ll = P(f"hurwitz({dk})")
    close(ll, P(f"lfun({dk},0,1)/lfun({dk},0)"))
    hk = -ll / 2 - ln(-dk) / 4
    close(hk, height(dk))
    extra = 0
    if dk != -4 * n:
        chi = int(P.kronecker(dk, 2))
        extra = ln(2) / (2 * (2 - chi))  # (r-1)log(r)/(2(r-chi)), r=2
    close(hk + extra, height(-4 * n))
    print(f"Colmez D_K={dk}: L'/L(0)={float(ll):.12f}; "
          f"conductor-2 shift={float(extra):.12f}")


def auxiliary_order_control(n, u, primes):
    # No character data enter either period average. u=9 tests a nonmaximal
    # baseline; even the factorization of u is unnecessary for the definition.
    h0, h1 = height(-4*u), height(-4*u*n*n)
    deficit = ln(n)/2 - (h1-h0)
    inert = [r for r in primes if int(P.kronecker(-4*u, r)) == -1]
    close(deficit, sum(ln(r)/(r+1) for r in inert))
    if len(inert) == 1:
        lo, hi = 5, n  # f(x) decreases here; toy inputs have no factor 2 or 3.
        while lo < hi:
            mid = (lo+hi)//2
            if ln(mid)/(mid+1) > deficit + TOL:
                lo = mid+1
            else:
                hi = mid
        assert lo == inert[0] and n % lo == 0
    print(f"mixed/split N={n} u={u}: deficit={float(deficit):.12f}; inert={inert}")


def volume_control(n, expected):
    data = P(f"quadclassunit({8*n*n})")
    h = int(data[0])
    index = data[3] / P("log(1+sqrt(2))")
    close(index, index.round())
    volume = h * int(index.round())
    chi = int(P.kronecker(8, n))
    u = n + chi - volume
    s2 = u*u + 2*(1-chi)*n
    s = isqrt(s2)
    assert s*s == s2 and split_sum(n, s) == expected
    print(f"real order N={n}: h={h}, unit index={int(index.round())}, volume={volume}, sum={s}")


def main():
    print(f"Python {platform.python_version()}, cypari2 {version('cypari2')}, PARI {P('version()')}")
    for n, pq in ((15, (3, 5)), (21, (3, 7)), (35, (5, 7))):
        field_control(n)
        ramified_control(n, pq)
    for n, u, pq in ((35, 1, (5, 7)), (35, 9, (5, 7)), (65, 1, (5, 13)),
                     (77, 1, (7, 11)), (77, 2, (7, 11)), (221, 2, (13, 17))):
        auxiliary_order_control(n, u, pq)

    # Algebra-only extrapolation to three factors, not a 5th-conductor trace.
    coeffs = P("prony(vector(6,j,sum(i=1,3,log([5,11,17][i])/[5,11,17][i]^(j-1))),3)")
    assert list(map(int, coeffs)) == [-33, 327, -935]
    print(f"three-prime moment recurrence: {coeffs}")

    c = P("log(eta(I))")
    for n in (1, 9, 12, 35, 55, 77, 143, 245, 1147):
        trace = P(f"horosum({n})")
        close(trace, P(f"horodiv({n})"))
        if n in (35, 55, 77, 143, 1147):
            sigma = int((trace/c).round())
            print(f"affine eta N={n}: sum={float(trace):.12f}, sigma={sigma}, "
                  f"split={split_sum(n, sigma-1-n)}")
    n = 3*1000003
    assert int((P(f"horodiv({n})")/c).round()) != int(P.sigma(n))
    print("unbalanced small-prime control: rounding alone fails as expected")

    for n, pq in ((15, (3, 5)), (55, (5, 11)), (77, (7, 11)), (161, (7, 23)),
                  (10403, (101, 103)), (1022117, (1009, 1013))):
        volume_control(n, pq)

    # The split sign is checked after the public resultant calculation.
    for s, n in ((7, 55), (7, 391), (23, 65)):
        assert P.kronecker(-s, n) == -1
        a = P(f"polresultant(polclass(-{s}),polclass(-8*{n}))")
        r = gcd(n, int(a % n))
        assert 1 < r < n and P.kronecker(-s, r) == -1
        print(f"CM norm s={s}, N={n}: gcd={r}")
    value = abs(int(P("polcoef(polclass(-55),0)")))
    assert value == 3**12 * 5**6 * 11**3 * 29**3 * 41**3
    print("j=0, D=-55 norm: 3^12 5^6 11^3 29^3 41^3")

    # A theta-inversion equality on a class which is not 2-torsion.
    q = P("Qfb(2,1,3)")
    assert P.qfbred(q**2) != P.qfbred(q**0) and P.qfbred(q**3) == P.qfbred(q**0)
    for x in range(-4, 5):
        for y in range(-4, 5):
            assert 2*x*x+x*y+3*y*y == 2*x*x-x*(-y)+3*(-y)**2
    print("D=-23: inverse classes have identical unoriented theta and order 3")


if __name__ == "__main__":
    main()
