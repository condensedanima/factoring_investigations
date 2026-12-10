"""python3 checks/conductor_seven_period.py; Python 3, standard library.
Three witnesses in the real conductor-nine power basis. Tests the period
readout without factors; witness construction is not part of the algorithm.
Also verifies the equal-norm virtual-unit certificate at N=667.
"""
from fractions import Fraction as F
from math import gcd
from platform import python_version


class Cubic:
    def __init__(self, n, constant, linear):
        self.n, self.c, self.l = n, constant, linear  # T^3=c+l*T

    def normcoeff(self, k):
        return k % self.n if self.n else k

    def add(self, a, b):
        return tuple(self.normcoeff(x+y) for x, y in zip(a, b))

    def mul(self, a, b):
        w = [0]*5
        for i, v in enumerate(a):
            for j, u in enumerate(b):
                w[i+j] += v*u
        for i in (4, 3):
            w[i-3] += self.c*w[i]
            w[i-2] += self.l*w[i]
        return tuple(self.normcoeff(k) for k in w[:3])

    def scale(self, a, k):
        return tuple(self.normcoeff(k*x) for x in a)

    def eval(self, poly, a):
        v = (0, 0, 0)
        for c in reversed(poly):
            v = self.add(self.mul(v, a), (c, 0, 0))
        return v


def project(n, t):
    # h=2cos(2π/9), rho(h)=2cos(8π/9)=−h²−h+2.
    A = Cubic(n, -1, 3)
    assert A.eval((-1, -2, 1, 1), t) == (0, 0, 0)
    rho = A.eval(t, (2, -1, -1))
    ts = [t]
    for _ in range(2):
        ts.append(A.eval((-2, 0, 1), ts[-1]))
    assert A.eval((-2, 0, 1), ts[2]) == t
    return tuple(gcd(n, *(x-y for x, y in zip(rho, v))) for v in ts)


def norm_pure(a, b, c, n):
    return a**3+n*b**3+n*n*c**3-3*n*a*b*c


def run():
    fixtures = [(451, (342, 164, 410), (41, 11, 1)),
                (1081, (378, 393, 1072), (1, 23, 47)),
                (1711, (1424, 783, 812), (29, 1, 59))]
    for n, t, expected in fixtures:
        assert n % 63 == 10 and project(n, t) == expected
    # Verify the conductor-seven Gaussian period identities over Q exactly.
    # Use directly the cubic roots t,D(t),D^2(t) in Q[t]/(t^3+t²−2t−1).
    # Shift v=3t+1: v^3−21v−7=0, with Q(v)=Q(t).
    A = Cubic(0, 7, 21)
    t = (F(-1, 3), F(1, 3), 0)
    d, dd = A.eval((-2, 0, 1), t), A.eval((-2, 0, 1), A.eval((-2, 0, 1), t))
    a, b = A.add(dd, A.scale(t, -1)), A.add(dd, A.scale(d, -1))  # G=a+bω
    def eisen_mul(u, v):
        x, y = u
        z, w = v
        yw = A.mul(y, w)
        return (A.add(A.mul(x, z), A.scale(yw, -1)),
                A.add(A.add(A.mul(x, w), A.mul(y, z)), A.scale(yw, -1)))
    g = (a, b)
    assert eisen_mul(eisen_mul(g, g), g) == ((-14, 0, 0), (-21, 0, 0))
    assert eisen_mul(g, (A.add(a, A.scale(b, -1)), A.scale(b, -1))) == ((7, 0, 0), (0, 0, 0))
    A = Cubic(0, 667, 0)
    b1 = (-2, 1, 0)
    b2 = tuple(F(v, 3) for v in (54688, -22493, 1858))
    v = tuple(F(k, 3) for k in (46, -14, 1))
    assert norm_pure(*b1, 667) == norm_pure(*b2, 667) == 659
    assert A.mul(b1, A.mul(v, A.mul(v, v))) == A.scale(b2, 23)
    print(f'Python {python_version()}; conductor-seven period gcds: {[row[2] for row in fixtures]}; '
          'both Gaussian period identities and the N=667 virtual-unit identity hold exactly.')


if __name__ == '__main__':
    run()
