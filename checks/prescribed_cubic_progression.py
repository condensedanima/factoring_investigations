"""Finite no-witness cubic progression control. Python 3.14 + SymPy; prints versions.
Run python3 checks/prescribed_cubic_progression.py. Fixed inputs below.
Expected: three arc controls (diagonal, unit, nonunit) passed. The LLL list gets
only N, a, d and a specified arc; exhaustive roots construct the reference law.
"""
from cmath import exp
from math import gcd, tau
from platform import python_version

import sympy as sp


def cubic_arc(n, a, d, center, radius):
    # Integer floor, not a floating cube root. Four-root reference is not an input.
    width = max(1, int(sp.integer_nthroot(n, 3)[0]) // 8)
    m = 2
    while (3*m)**2 * 2**(3*m-1)*width**(6*m-2) >= n**(2*m-2):
        m += 1
    dim = 3*m
    symbol = sp.Symbol('X')
    out = set()
    for lo in range(center-radius, center+radius+1, 2*width+1):
        shift = lo+width
        t = symbol+shift
        base = sp.Poly(t*(t*t-4*d*d*a), symbol)
        f = sp.Poly.from_list([1] + [int((base.nth(i)+n//2) % n-n//2) for i in (2, 1, 0)], symbol)
        rows = []
        for j in range(m):
            for i in range(3):
                g = sp.Poly(symbol**i, symbol) * f**j * n**(m-1-j)
                rows.append([int(g.nth(k))*width**k for k in range(dim)])
        row = sp.Matrix(rows).lll(delta=sp.Rational(3, 4)).row(0)
        g = sp.Poly.from_list([int(row[k])//width**k for k in reversed(range(dim))], symbol)
        for y in g.ground_roots():
            if y.is_Integer and abs(y) <= width:
                x = shift+int(y)
                if center-radius <= x <= center+radius and x*(x*x-4*d*d*a) % n == 0:
                    out.add(x % n)
    return out


def main():
    n, a, d, start, length, radius = 101*113, 97, 79, 13, 9499, 7
    roots = [s for s in range(n) if s*s % n == a]
    assert len(roots) == 4
    e = [exp(1j*tau*k/n) for k in range(n)]
    phase = lambda s: 1j**(s % 4)
    density = lambda k: abs(sum(phase(s)*e[k*s % n] for s in roots))**2 / 4
    def avg(h):
        r = h % n
        return (1-e[(length*r) % n]) / (length*(1-e[r])) if r else 1
    kinds = set()
    for v in [0, (2*d*roots[0]) % n + 1, 101]:
        modes = cubic_arc(n, a, d, v, radius)
        assert modes == {x % n for x in range(v-radius, v+radius+1) if x*(x*x-4*d*d*a) % n == 0}
        direct = sum(density((start+j*d) % n) * e[-j*v % n] for j in range(length)) / length
        approx = avg(-v)
        for x in modes-{0}:
            h = x * pow(d, -1, n) % n
            if gcd(x, n) != 1:
                g = gcd(x, n)
                assert 1 < g < n
                kinds.add('divisor')
                # Recover both local-root lists using this gcd, not the reference list.
                q = n//g
                local = {(i+g*((j-i)*pow(g, -1, q) % q)) % n
                         for i in range(g) if i*i % g == a % g
                         for j in range(q) if j*j % q == a % q}
                pairs = [(s,(s-h) % n) for s in local if (s-h) % n in local]
            else:
                s = h*pow(2, -1, n) % n
                assert s*s % n == a
                pairs = [(s,-s % n)]
                kinds.add('unit')
            approx += sum(phase(s)*phase(t).conjugate() for s,t in pairs) * e[start*h % n]*avg(x-v)/4
        if v == 0:
            assert modes == {0}
            kinds.add('diagonal')
        assert abs(direct-approx) <= 3*n/(2*length*radius) + 1e-10
    assert kinds == {'diagonal','unit','divisor'}
    print(f'Python {python_version()}, SymPy {sp.__version__}; three cubic arc and phased progression controls passed')


if __name__ == '__main__':
    main()
