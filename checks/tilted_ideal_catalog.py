"""All primitive small signed norms in a bounded real window of an oriented ideal.

python3 checks/tilted_ideal_catalog.py [N [K J]]; standard library. With no
arguments compares the whole catalog to coordinate enumeration, including a
prime-power slope and both angle endpoints, then runs an N-only factor search.
The cost is polynomial in bitlength(D*M), K and J, not in the coordinate box.
"""
from math import gcd, isqrt
from platform import python_version
import sys

from anchored_partial_packet import roots, split
from near_square_all_rows import coprimes
from selectable_reciprocal_rows import extract


def cell(D, M, h, j, K):
    # Embedded coordinates with theta approximated from below; one scalar
    # clears both dyadic denominators. Keep the original basis alongside them.
    k = 2*abs(j)+4
    scale, theta = 1 << k, isqrt(D << (2*k))

    def embed(x, y):
        return ((scale*x+theta*y) << (abs(j)+j), (scale*x-theta*y) << (abs(j)-j))

    u, v = (M, 0), (h, 1)
    a, b = embed(*u), embed(*v)
    det = abs(a[0]*b[1]-a[1]*b[0])
    A, B, C = a[0]**2+a[1]**2, a[0]*b[0]+a[1]*b[1], b[0]**2+b[1]**2
    while True:
        if C < A:
            u, v, A, C = v, u, C, A
        if 2*abs(B) <= A:
            break
        t = (2*B+A)//(2*A)
        v = v[0]-t*u[0], v[1]-t*u[1]
        C, B = C-2*t*B+t*t*A, B-t*A
    # No scan down a very short lattice line: only its primitive generator.
    radius2 = 3*K*det
    if A <= radius2:
        yield u
    for l in range(1, isqrt(radius2*A)//det+1):
        s = isqrt(radius2*A-(det*l)**2)
        for i in range(-((B*l+s)//A), (s-B*l)//A+1):
            if gcd(i, l) == 1:
                yield i*u[0]+l*v[0], i*u[1]+l*v[1]


def in_window(D, M, x, y, K, J):
    norm = abs(x*x-D*y*y)
    if norm*norm > (K*M)**2*D:
        return False
    margin = (norm << (2*J))-x*x-D*y*y
    return margin >= 0 and margin*margin >= 4*D*(x*y)**2


def catalog(D, M, h, K, J):
    if D <= 1 or isqrt(D)**2 == D or M < 1 or (h*h-D) % M or K < 1 or J < 0:
        raise ValueError('expected nonsquare D > 1, slope h^2 = D mod M > 0, K >= 1, J >= 0')
    h %= M
    seen = set()
    for j in range(-J, J+1):
        for x, y in cell(D, M, h, j, K):
            if y < 0 or (y == 0 and x < 0):
                x, y = -x, -y
            if (x, y) not in seen and in_window(D, M, x, y, K, J):
                seen.add((x, y))
                yield x, y


def factor_packet(n, K, J):
    if n <= 2 or n % 2 == 0 or isqrt(n)**2 == n:
        return split(n)
    L = n.bit_length()
    m = isqrt(n)+2+(isqrt(n) & 1)
    if m >= n:
        return split(n)
    g = gcd(m, n)
    if g != 1:
        return g, 'anchor gcd'
    a = m*m-n
    hint = split(a) if 1 < a < n else None
    basis = coprimes([a, hint[0]] if hint else [a])
    probes = set()
    invm = pow(m, -1, n)
    # (1,0,1) is the ordinary order; other branches need no class test.
    anchors = {(1, 0, 1)}
    for h in roots(a, m, basis, L):
        if 2*h > a:
            h -= a
        g = gcd(h, n)
        if 1 < g < n:
            return g, 'branch gcd'
        if g == n:
            continue
        b = (h*h-n)//a
        anchors.add((b, h % abs(b), h*invm % n))
    for b, h, wb in sorted(anchors):
        invw = pow(wb, -1, n)
        for x, y in catalog(n, abs(b), h, K, J):
            e, r = divmod(x*x-n*y*y, b)
            w = x*invw % n
            assert not r and (w*w-e) % n == 0
            g = gcd(w, n)
            if 1 < g < n:
                return g, 'catalog gcd'
            if g == 1:
                probes.add((w, e))
    factor, _ = extract(n, sorted(probes))
    return (factor.value, factor.source) if factor else None


def direct(D, M, h, K, J):
    # Independent finite reference: compare the two absolute embeddings by
    # their sum and product at the endpoint (r+r^-1 increases for r >= 1).
    bound = (1 << J)*(1+isqrt(M*K*(1+isqrt(D))))
    out = set()
    for y in range(bound//isqrt(D)+1):
        for x in range(-bound if y else 1, bound+1):
            if (x-h*y) % M or gcd((x-h*y)//M, y) != 1:
                continue
            norm = abs(x*x-D*y*y)
            if norm <= isqrt(D*(M*K)**2) and ((2*(x*x+D*y*y)) << (2*J)) <= ((1 << (4*J))+1)*norm:
                out.add((x, y))
    return out


def report(n, K, J):
    hit = factor_packet(n, K, J)
    if hit:
        assert 1 < hit[0] < n and n % hit[0] == 0
    print(f'N={n} K={K} J={J}: {hit}')
    return hit


if __name__ == '__main__':
    print('Python', python_version())
    if len(sys.argv) > 1:
        n = int(sys.argv[1]); K, J = map(int, sys.argv[2:]) if len(sys.argv) > 2 else (2, n.bit_length())
        report(n, K, J)
    else:
        for D, M, h in ((21, 1, 0), (21, 5, 1), (21, 25, 11), (77, 19, 1)):
            for J in (0, 1, 3):
                for K in (1, 3):
                    assert set(catalog(D, M, h, K, J)) == direct(D, M, h, K, J)
        assert set(catalog((1 << 521)-1, 1, 0, 1, 0)) == {(1, 0)}
        print('24 exact catalogs and the thin-lattice control passed')
        assert report(1031, 1, 4) is None
        assert report(12367, 2, 14) is not None
        report(110021, 2, 17)
