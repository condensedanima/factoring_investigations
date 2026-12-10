"""Public j=1728 splitter and finite arithmetic controls. Run with Python 3."""

from math import gcd


def division_value(n, x, y, d, k):
    """psi_k(x,y) for y^2=x^3+d*x, with 2*y invertible modulo n."""
    x2 = x * x % n
    x4 = x2 * x2 % n
    d2 = d * d % n
    inv = pow(2 * y, -1, n)
    v = {0: 0, 1: 1, 2: 2*y % n,
         3: (3*x4 + 6*d*x2 - d2) % n,
         4: 4*y*(x4*x2 + 5*d*x4 - 5*d2*x2 - d2*d) % n}
    todo = [k]
    while todo:
        j = todo[-1]
        if j in v:
            todo.pop()
            continue
        h = j // 2
        deps = (h-1, h, h+1, h+2) if j % 2 else (h-2, h-1, h, h+1, h+2)
        missing = next((i for i in deps if i not in v), None)
        if missing is not None:
            todo.append(missing)
        elif j % 2:
            v[j] = (v[h+2]*pow(v[h], 3, n) - v[h-1]*pow(v[h+1], 3, n)) % n
        else:
            v[j] = (v[h]*inv*(v[h+2]*pow(v[h-1], 2, n)
                              - v[h-2]*pow(v[h+1], 2, n))) % n
    return v[k]


def trial(n, x, y):
    """One trial on an odd integer with independent uniform public residues x,y."""
    for t in (x, y):
        g = gcd(t, n)
        if g != 1:
            return g if g < n else None
    d = ((y*y - x**3) * pow(x, -1, n)) % n
    g = gcd(d, n)
    if g == 1:
        g = gcd(division_value(n, x, y, d, n-1), n)
    return g if 1 < g < n else None


def add(p, d, a, b):
    """Independent prime-field affine group law for the small exhaustive control."""
    if a is None:
        return b
    if b is None:
        return a
    x, y = a
    u, v = b
    if x == u and (y + v) % p == 0:
        return None
    slope = ((3*x*x+d)*pow(2*y, -1, p) if x == u
             else (v-y)*pow(u-x, -1, p)) % p
    t = (slope*slope-x-u) % p
    return t, (slope*(x-t)-y) % p


def main():
    for p in (5, 7, 13, 17, 19):
        for x in range(1, p):
            for y in range(1, p):
                d = (y*y - x**3)*pow(x, -1, p) % p
                if not d:
                    continue
                a = None
                for k in range(1, 2*p+1):
                    a = add(p, d, a, (x, y))
                    assert (division_value(p, x, y, d, k) == 0) == (a is None)
    # Fixed promise/negative controls. p,q and the group order are not trial inputs.
    n = 74462131
    x, y, d = 1, 6, 35
    assert division_value(n, x, y, d, n-1) == 20233230
    p = trial(n, x, y)
    assert p == 409
    q = n // p
    nr = 1 + sum(1 if z == 0 else 2 if pow(z, (p-1)//2, p) == 1 else 0
                 for t in range(p) for z in [(t**3+d*t) % p])
    assert nr == 370 and (n-1) % nr == 0 and q == 182059
    for order, marker, o in zip((p-1, p+1, q-1, q+1), (17, 41, 19, 9103),
                                (16, 40, 18, 4551)):
        assert order % marker == 0
        assert next(j for j in range(1, marker) if pow(n, j, marker) == 1) == o
    print(f'N={n}, P=(1,6), D={d}, psi_(N-1)={20233230}, factor={p}, local order={nr}')


if __name__ == '__main__':
    main()
