"""Python 3.14/stdlib. Run python3 checks/jacobi_center_calibration.py.
Fixed moduli 33, 35, 65, 77. Expected: both local characters, exact cancellation
on Blum inputs, and all phased density identities passed. Exhaustion of conics
on these small moduli provides reference points, not the asymptotic solver.
"""
from cmath import exp
from math import gcd, tau


def main():
    signs = set()
    for p, q in [(3, 11), (5, 7), (5, 13), (7, 11)]:
        n = p*q
        units = [j for j in range(1, n) if gcd(n, j) == 1]
        mixed = next(j for j in units if j % p == 1 and j % q == q-1)
        e = [exp(1j*tau*k/n) for k in range(n)]
        def leg(x, r):
            t = pow(x % r, (r-1)//2, r)
            return -1 if t == r-1 else t
        def jac(x):
            return leg(x, p)*leg(x, q)
        bs = {n-1} if jac(n-1) == 1 else set()
        bs.update(next(j for j in units if jac(j) == 1 and leg(j, p) == s) for s in [-1, 1])
        for a in sorted({x*x % n for x in units})[:4]:
            roots = [x for x in units if x*x % n == a]
            w = roots[0]
            for b in bs:
                sign = leg(b,p)
                signs.add(sign)
                pts = [(u,v) for u in range(n) for v in range(n) if (u*u-a*v*v-b) % n == 0]
                assert pts
                for u,v in pts:
                    s = {r: jac(u+v*r) for r in roots}
                    assert all(s[r] == s[-r % n] and s[r]*s[r*mixed % n] == sign for r in roots)
                s = {r: jac(pts[-1][0]+pts[-1][1]*r) for r in roots}
                for k in range(n):
                    x, y = e[k*w % n].real, e[k*w*mixed % n].real
                    true, easy = (x+y)**2, x*x+y*y
                    phased = abs(sum(s[r]*e[k*r % n] for r in roots))**2/4
                    quarter = abs(sum((1 if s[r] == 1 else 1j)*e[k*r % n] for r in roots))**2/4
                    assert abs(phased-(easy+sign*(true-easy))) < 1e-10
                    assert abs(quarter-(easy+(1+sign)/2*(true-easy))) < 1e-10
                    if b == n-1 and p % 4 == q % 4 == 3:
                        native = abs(sum((1 if jac(r) == 1 else 1j)*e[k*r % n] for r in roots))**2/4
                        assert abs(native-easy) < 1e-10
    assert signs == {-1,1}
    print('Both local characters, Blum cancellation and phased density identities passed')


if __name__ == '__main__':
    main()
