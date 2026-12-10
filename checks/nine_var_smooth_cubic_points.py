#!/usr/bin/env python3
"""Finite controls for the accompanying nonary cubic note; no input or network."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod
from platform import python_version

import sympy as S

X = S.symbols('x:3')
Y = S.symbols('y:3')
Z = S.symbols('z:3')
V = X + Y + Z
N, R, P = 187, 17, 11  # K inert at R, split at P; L the reverse
A, B = (3553, 4199, -323), (478, -4, -65)


def discriminant_root(a):
    return a*a + 3*a + 9


def roots(a, m):
    return [t for t in range(m) if (t**3-a*t*t-(a+3)*t-1) % m == 0]


@cache
def companion(a):
    return S.Matrix([[0, 0, 1], [1, 0, a+3], [0, 1, a]])


def element(a, xyz):
    m = companion(a)
    return xyz[0]*S.eye(3) + xyz[1]*m + xyz[2]*m**2


@cache
def norm(a):
    return element(a, X).det().expand()


def at(f, block):
    return f.xreplace(dict(zip(X, block)))


def residue_polynomial(f, variables, p):
    return S.Poly(f, *variables, modulus=p).as_expr()


def smoothed(n):
    t = 19
    z = Z if n == 9 else Z[:2] + (S.Integer(0),)
    vv = V[:n]
    u, v = norm(13), at(norm(0), Y)
    f0 = u - N*v - N**2*at(norm(0), z)
    target6 = (6*u + 3*z[0]*(element(13, X)**2).trace() + z[0]**3
               - N*(6*v + 3*z[1]*(element(0, Y)**2).trace() + z[1]**3) + 6*z[2]**3)
    h = residue_polynomial(pow(6*N**3, -1, t)*(target6-6*f0), vv, t)
    assert h.subs(dict.fromkeys(z[:n-6], 0)) == 0
    f = (f0 + N**3*h).expand()
    assert residue_polynomial(6*f-target6, vv, t) == 0
    assert len(roots(13, t)) == len(roots(0, t)) == 3
    return f


def vp(n, p):
    n = abs(int(n))
    assert n
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def unequal_prime(n, modulus):
    for v in (abs(n.numerator), n.denominator):
        while v and v % modulus == 0:
            v //= modulus
        d = gcd(v, modulus)
        if 1 < d < modulus:
            return d
    return None


def finite_sums():
    s, r = 5, 7
    n = s*r
    a = next(3*k+1 for k in range(n) if len(roots(3*k+1, s)) == 3 and not roots(3*k+1, r))
    b = next(discriminant_root(a)*k for k in range(n) if not roots(discriminant_root(a)*k, s)
             and len(roots(discriminant_root(a)*k, r)) == 3)
    assert gcd(discriminant_root(a), discriminant_root(b)) == 1
    ev = S.lambdify(X, norm(a), 'math')
    gz = [S.lambdify(X, S.diff(norm(a), x), 'math') for x in X]
    totals = []
    for p in (s, r):
        zero = [x for x in product(range(p), repeat=3) if ev(*x) % p == 0]
        regular = sum(any(g(*x) % p for g in gz) for x in zero)
        assert (len(zero), regular) == ((3*p*p-3*p+1, 3*(p-1)**2) if p == s else (1, 0))
        split = roots(a, p)
        for w in product(range(p), repeat=3):
            # In the split case take w in the dual coordinates to the three embeddings.
            u = tuple(sum(w[j]*split[j]**i for j in range(3)) % p for i in range(3)) if split else w
            hist = Counter(sum(xi*ui for xi, ui in zip(x, u)) % p for x in zero)
            assert all(hist[i] == hist[1] for i in range(1, p))
            fourier = hist[0] - hist[1]  # exact, since sum of nontrivial p-th roots is -1
            k = sum(bool(wi) for wi in w)
            predicted = (3*p*p-3*p+1, (p-1)**2, 1-p, 1)[k] if split else 1
            assert fourier == predicted
            if not k:
                totals.append(p**6*(p*fourier-p**3))
        count_e = Counter(ev(*x) % p for x in product(range(p), repeat=3))
        assert len(set(count_e[i] for i in range(1, p))) == 1
        assert count_e[0]-count_e[1] == (p*(2*p-1) if split else -p*(p+1))
    count = sum(ev(*x) % n == 0 for x in product(range(n), repeat=3))
    assert count == 3*s*s-3*s+1
    # Fixed-unit phase at N: CRT factors, compare to direct Ramanujan projection by unit averaging.
    fixed = -n**7*(r+1)*(2*s-1)
    assert prod(totals) == (r-1)*(s-1)*fixed
    delta = -fixed//n**7 - 2*n + 1
    assert delta == 2*s-r and s*(2*s-delta) == n
    print(f'Fourier: N={n}, (a,b)=({a},{b}), norm-zero count={count}, fixed phase/N^7={fixed//n**7}, all {s**3+r**3} twists checked')


def lift_one(f, variables, p, point, steps):
    ev = S.lambdify(variables, f, 'math')
    point = list(point)
    assert ev(*point) % p == 0
    direction = next(i for i, v in enumerate(variables) if S.diff(f, v).subs(dict(zip(variables, point))) % p)
    modulus = p
    for k in range(steps):
        # Choose every free next digit in advance; exactly one pivot digit must work.
        q = [a + modulus*((j+2*k+1) % p if j != direction else 0) for j, a in enumerate(point)]
        good = []
        for d in range(p):
            q[direction] = point[direction]+d*modulus
            if ev(*q) % (modulus*p) == 0:
                good.append(q[direction])
        assert len(good) == 1
        q[direction] = good[0]
        point, modulus = q, modulus*p
    return point


def local_patch(f):
    for p, a, block in ((P, 13, X), (R, 0, Y)):
        var = V
        g = f if p == P else S.Poly(f.xreplace({x:p*x for x in X}), *V).exquo_ground(p).as_expr()
        if p == R:
            assert residue_polynomial(g+P*at(norm(0), Y), var, p) == 0
        t = roots(a, p)[0]
        point = [0]*9
        point[var.index(block[0])], point[var.index(block[1])] = -t, 1
        lift_one(g, var, p, point, 3)
    print('Hensel charts: s=11 smooth X patch and r=17 scaled smooth Y patch lift through p^4')


def restrict_root(block, t, power):
    a, b, c = block
    return {a:power*a - t*b - t*t*c}


def minimization(forms):
    for n, f in forms.items():
        moves = []
        for p in (P, R):
            if p == P:
                tr = restrict_root(X, roots(13, p)[0], p)
                d, index = 1, 1
            else:
                h = 2 if n == 6 else 1
                tr = {x:p*x for x in X} | restrict_root(Y, roots(0, p**h)[0], p**h)
                d, index = 1+h, 3+h
            # Mix source columns unimodularly; determinant and content must not depend on these coordinates.
            changed = f.xreplace(tr).xreplace({X[1]:X[1]+Y[1], Y[0]:Y[0]-X[2]})
            coeff = int(S.Poly(changed, *V[:n]).content())
            assert vp(coeff, p) >= d and 3*index < n*d
            assert unequal_prime(Fraction(p**d), N) == p
            moves.append((index, d))
        for k in range(19):
            a, b, c = ((k-j+2)//3 for j in range(3))
            det_min = 3*a+3*b+(n-6)*c
            assert 3*det_min >= n*k
            if n == 9:
                assert det_min == 3*k
        # An N-power at the public first step changes both primes together.
        common = int(S.Poly(f.xreplace({x:N*x for x in X}), *V[:n]).content())
        assert min(vp(common, R), vp(common, P)) == 1
        print(f'lattice n={n}: (index exponent, scalar exponent) at (s,r)={moves}; public first scalar exponent=1')


def curve_and_slices():
    t = S.symbols('t', real=True)
    m = companion(13)
    sig = -(S.eye(3)+m).inv()
    sig2 = -(S.eye(3)+sig).inv()
    h = t*S.eye(3)+m
    nh = h.det().expand()
    v = (element(13, A)*(t*S.eye(3)+sig)**2*(t*S.eye(3)+sig2))[:, 0]
    coords = [a.expand() for a in v] + [b*nh for b in B]
    assert S.Poly(nh, t).is_irreducible
    assert S.gcd_list(coords).is_Integer and max(S.degree(c, t) for c in coords) == 3
    nk = int(at(norm(13), A))
    assert nk == N*int(at(norm(0), B))
    assert (at(norm(13), coords[:3])-nk*nh**3).expand() == 0
    assert (at(norm(13), coords[:3])-N*at(norm(0), coords[3:])).expand() == 0
    vals = vp(nk, R), vp(nk, P)
    assert vals[0] % 3 == 0 and vals[1] % 3 == 1
    for j in range(-3, 4):
        hrat = Fraction(P, R)**j
        assert unequal_prime(Fraction(nk)*hrat**3, N) in (P, R)
    point = [S.expand(c.subs(t, S.I)) for c in coords]
    norm2 = S.expand(at(norm(13), point[:3])*S.conjugate(at(norm(13), point[:3])))
    assert unequal_prime(Fraction(int(norm2)), N) in (P, R)
    # A soluble projective three-space: recover the factor from its plane matrix alone.
    mix = S.Matrix([[1,1,0,0],[0,1,1,0],[0,0,1,1],[1,1,0,1]])
    project_x = mix[:3,:]
    kernel = S.Matrix([(-1)**j*project_x[:,[i for i in range(4) if i != j]].det()
                       for j in range(4)])
    assert project_x*kernel == S.zeros(3,1) and abs(mix.det()) == 1
    y = S.Matrix(B)*mix[3,:]*kernel
    assert gcd(N,int(at(norm(0),y))) == R
    # Replacing B by the unit makes the same full-projection slice r-adically impossible.
    assert all(at(norm(0),(k,0,0)) % R for k in range(1,R))
    # Quadratic point descent: real and imaginary parts span a Q-line with conjugate roots.
    u, w = [S.re(z) for z in point], [S.im(z) for z in point]
    line = [a+t*b for a, b in zip(u, w)]
    cut = S.Poly(at(norm(13), line[:3])-N*at(norm(0), line[3:]), t)
    residual = cut.exquo(S.Poly(t*t+1, t))
    if residual.degree() == 1:
        aa, bb = residual.all_coeffs()
        pt = [int(aa*x-bb*y) for x, y in zip(u, w)]
    else:
        assert residual.degree() == 0
        pt = [int(z) for z in w]
    g = gcd(*pt)
    pt = [c//g for c in pt]
    assert at(norm(13), pt[:3]) == N*at(norm(0), pt[3:]) and gcd(N, *pt[:3]) == R
    print(f'curve: degree=3, common norm divisor=(degree 3, order 3), v_(r,s)(norm X)={vals}, quadratic chord gcd={R}')


def padding(f):
    ev = S.lambdify(V, f, 'math')
    assert ev(1,0,0,0,0,0,0,0,0)-1 == 0
    assert ev(0,0,0,1,0,0,0,0,0)+N == 0
    # W=1. Actual univariate/block equations for each local escape, including the smoothing.
    c = 2
    for e, p in ((0,R),(1,P),(2,P),(3,P),(4,P),(5,P)):
        if e == 0:
            eq = norm(13) + c
        elif e == 1:
            eq = norm(0) - c
        elif e == 2:
            eq = -f.subs(dict.fromkeys(X+Y, 0)).xreplace(dict(zip(Z, X)))/N**2 - c
        else:
            eq = norm(13)+p**(e-3)*(N//p)**e*c
        fn = S.lambdify(X, eq, 'math')
        deriv = [S.lambdify(X, S.diff(eq, x), 'math') for x in X]
        point = next(x for x in product(range(p), repeat=3) if fn(*x) % p == 0 and any(g(*x) % p for g in deriv))
        lift_one(eq, X, p, point, 3)
    # Smooth fixed 2-adically anisotropic pads in up to nine variables.
    a0 = norm(0)+2*at(norm(0), Y)+4*at(norm(0), Z)
    diag = sum(x**3 for x in V)
    ani = a0 + 8*residue_polynomial(pow(8,-1,5)*(diag-a0), V, 5)
    assert residue_polynomial(ani-diag, V, 5) == 0
    normval = S.lambdify(X, norm(0), 'math')
    hist = Counter((normval(*v)%8, any(a%2 for a in v)) for v in product(range(8), repeat=3))
    prim8 = sum(c1*c2*c3 for (i,a),c1 in hist.items() for (j,b),c2 in hist.items()
                for (k,c),c3 in hist.items() if (a or b or c) and (i+2*j+4*k)%8 == 0)
    assert prim8 == 0
    # Archimedean digit gap on a binary soluble base and two smooth anisotropic unary blocks.
    radius, radix = 2, 101
    assert radix > 9*radius**3
    short = [(x,y,w,z) for x,y,w,z in product(range(-radius,radius+1),repeat=4)
             if gcd(x,y,w,z) == 1 and x**3-8*y**3+radix*w**3+radix**2*z**3 == 0]
    assert short == [(-2,-1,0,0),(2,1,0,0)]
    print(f'padding: e=0..5 local escapes lift, exact rational escapes at e=0,1; primitive zeros of fixed pad mod 8={prim8}; short digit zeros={len(short)}')


def conductor_layers():
    def moment(p, m, split):
        if m <= 0:
            return Fraction(1)
        if split:
            return (1+m*(1-Fraction(1,p)))/p**m
        res = Fraction(1,p**(3*((m+2)//3)))
        if m % 3 == 1:
            res -= (1-Fraction(1,p**3))/((p-1)*p**(m-1))
        return res

    for p, field_parameter, max_m in ((2,0,3),(3,1,3),(5,1,2),(7,0,2)):
        if roots(field_parameter, p):
            field_parameter = next(a for a in range(p) if not roots(a, p))
        ev = S.lambdify(X, norm(field_parameter), 'math')
        for m in range(1, max_m+1):
            q = p**m
            hist = [Counter(), Counter()]
            for vec in product(range(q), repeat=3):
                hist[0][ev(*vec) % q] += 1
                hist[1][prod(vec) % q] += 1
            for split in (0,1):
                counts = hist[split]
                assert Fraction(counts[0]-counts[q//p], q**3) == moment(p,m,split)
                other = hist[1-split]
                # Two folded histograms, avoiding enumeration of (Z/q)^9.
                tail = Counter()
                for u,h in other.items():
                    for v,j in other.items():
                        tail[(p*u+p*p*v)%q] += h*j
                density = Fraction(sum(counts[u]*tail[u] for u in counts), q**8)
                formula = 1+sum((p**k-p**(k-1))*moment(p,k,split)
                                *moment(p,k-1,1-split)*moment(p,k-2,1-split)
                                for k in range(1,m+1))
                assert density == formula
    print('prime-power densities: both orientations at p=2,3 through p^3 and p=5,7 through p^2')


def polar():
    # Coefficient identities underlying the polar hyperplane/quadric step and the definite example.
    x, y = S.symbols('x y')
    lhs = norm(13).subs(dict(zip(X, (x+y, 2*x-y, 3*y))))
    px = S.Poly(lhs, x, y)
    assert px.coeff_monomial(x*x*y) == sum(S.diff(norm(13), a).subs(dict(zip(X,(1,2,0))))*b for a,b in zip(X,(1,-1,3)))
    z = S.symbols('z0:9')
    h = z[0]**3 + sum(z[0]*a*a+a**3 for a in z[1:])
    v = dict(zip(z, (1,)+(0,)*8))
    assert S.hessian(h,z).subs(v)[1:,1:] == 2*S.eye(8)
    derivatives = [S.lambdify(z, S.diff(h,a), 'math') for a in z]
    for bits in product((0,1),repeat=8):
        point = (3,)+tuple(-2*i for i in bits)
        assert [g(*point) for g in derivatives] == [27+4*sum(bits)]+[0]*8
    # Rank-one algebraic pencil member, but two independent Gaussian row constraints.
    u, v = S.Matrix([1,0,2,1]), S.Matrix([0,1,1,-1])
    d0, d1 = u*u.T+2*v*v.T, u*v.T+v*u.T
    w = u+S.sqrt(2)*v
    assert (d0+S.sqrt(2)*d1-w*w.T).applyfunc(S.expand) == S.zeros(4)
    cut = S.Matrix.hstack(*S.Matrix.hstack(u,v).T.nullspace())
    assert cut.cols == 2 and d0*cut == d1*cut == S.zeros(4,2)
    # Under z=x+iy, zbar=x-iy, the complexified real pencil splits in two.
    ii = S.I
    a, b = S.symbols('a b', real=True)
    c, d = S.Matrix([[1,2],[2,3]]), S.Matrix([[4,-1],[-1,2]])
    zero, eye = S.zeros(2), S.eye(2)
    change = S.BlockMatrix([[eye,ii*eye],[eye,-ii*eye]]).as_explicit()
    real = S.BlockMatrix([[c,-d],[-d,-c]]).as_explicit()
    imag = S.BlockMatrix([[d,c],[c,-d]]).as_explicit()
    joint = S.diag((a-ii*b)*(c+ii*d)/2,(a+ii*b)*(c-ii*d)/2)
    assert (change.T*joint*change-a*real-b*imag).applyfunc(S.expand) == S.diag(zero,zero)
    # Cubing a Gaussian point gives rational leading values after imaginary diagonal cancellation.
    coeff = (1+2*S.I, 2-2*S.I, -3+3*S.I, 6-3*S.I)
    assert S.expand(sum(coeff[:2])) == S.expand(sum(coeff[2:])) == 3
    assert sum(c*i**3 for c,i in zip(coeff,(1,1,-1,-1))) == 0
    k = 7*6
    bound = k*(k+1)//2 + k*(8*(2*k)**2+3*(2*k)-1)+1
    assert bound == 2_382_262
    # A balanced Fermat polar cut. Its tangent hyperplane section is smooth:
    # no signed sum of seven ones and an eight is zero.
    vv = S.Matrix([1,1,1,1,-1,-1,-1,-2])
    J, col = S.diag(*vv), S.eye(8).col
    assert sum(t**3 for t in vv) == -7
    assert all(sum(sign*t**3 for sign,t in zip(signs,vv)) for signs in product((-1,1),repeat=8))
    w = col(0)+col(1)-2*col(2)
    def reflect(u):
        return u-2*(w.T*J*u)[0]*w/(w.T*J*w)[0]
    plane = S.Matrix.hstack(reflect(col(0)-col(4)),reflect(col(1)-col(5)))
    assert plane.T*J*plane == S.zeros(2) and vv.T*J*plane == S.zeros(1,2)
    fplane = sum(t**3 for t in plane*S.Matrix([x,y]))
    assert S.discriminant(fplane.subs(y,1),x) == S.Rational(16,9)
    smooth = 1
    for _ in range(6):
        smooth = 2*smooth+4
    assert smooth == 316
    print(f'polar controls: rank descent, balanced smooth cut; diagonal-7 conditional n={bound} arbitrary, {smooth} smooth')


def main():
    print(f'Python {python_version()} SymPy {S.__version__}')
    finite_sums()
    conductor_layers()
    had = S.Matrix([[1,1,1,1],[1,-1,-1,1],[-1,1,-1,1],[-1,-1,1,1]])
    a,b,c,v = (*X, Z[0])
    assert abs(had.det()) == 16
    assert (sum(x**3 for x in had*S.Matrix([a,b,c,v]))-24*a*b*c-12*v*(a*a+b*b+c*c)-4*v**3).expand() == 0
    for t in (13,0):
        assert (S.hessian(norm(t), X).det()-2*discriminant_root(t)**2*norm(t)).expand() == 0
    forms = {6:norm(13)-N*at(norm(0),Y), 8:smoothed(8), 9:smoothed(9)}
    for n, f in forms.items():
        assert f.subs(dict(zip(V[:n], A+B+(0,)*(n-6)))) == 0
    local_patch(forms[9])
    minimization(forms)
    curve_and_slices()
    padding(forms[9])
    polar()


if __name__ == '__main__':
    main()
