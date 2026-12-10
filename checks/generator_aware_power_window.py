"""python3 checks/generator_aware_power_window.py   (CPython 3.10+, stdlib only)

Generator-aware power windows around the factoring exponent E=(N-1)/2.
All moduli are built inside the script.  The factors are used only to certify
statements and to build fixtures, never by a decision procedure.

  S1  exact public data about the short logarithm d=(p+q-2)/2
  S2  the order-density landscape kappa(k), exact on one full unit group
  S3  E-bisect: decoding d from a weak sign statistic supplied by an oracle
  S4  certificate barrier: a t-entry table gives acceptance 2t/B at range B
  S5  cross-base profiles of fixed and generator-aware scores
  S6  why the order theorem is vacuous at short-log widths

Fixed seeds.  Finite controls of identities and of a decoder, not asymptotic
statements about any candidate score.
"""
from math import gcd, isqrt, log
from random import Random
from sys import version

MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)  # deterministic below 3.3e24
SQRT2 = 2 ** .5


def is_prime(n):
    if n < 2:
        return False
    for p in MR:
        if n % p == 0:
            return n == p
    s, d = 0, n - 1
    while d % 2 == 0:
        s, d = s + 1, d // 2
    for a in MR:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(n):
    n = max(n, 2)
    while not is_prime(n):
        n += 1
    return n


def jacobi(a, n):
    a %= n
    s = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            s = -s
        a %= n
    return s if n == 1 else 0


def unit(rng, n):
    while True:
        g = rng.randrange(2, n)
        if gcd(g, n) == 1:
            return g


def v2(m):
    return (m & -m).bit_length() - 1


def public_box(p, q):
    """D0=ceil(sqrt N)-1 and a width W with d-D0 in [0,W] whenever q<=2p."""
    n = p * q
    s = isqrt(n)
    return (s - 1 if s * s == n else s), int(((SQRT2 + 1 / SQRT2) / 2 - 1) * s) + 1


def fixtures():
    out = []
    for seed, bits, ratio in ((11, 20, 1.37), (12, 22, 1.91), (13, 26, 1.5)):
        rng = Random(seed)
        p = next_prime(rng.randrange(1 << (bits - 1), 1 << bits))
        q = next_prime(int(p * ratio) + rng.randrange(p // 128))
        assert p < q <= 2 * p and is_prime(p) and is_prime(q)
        out.append((f'balanced primes of {bits} bits', p, q))
    h = 2 * 3 * 5 * 7 * 11 * 13
    pair = None
    for a in range(2, 400):
        for b in range(a + 1, 2 * a):
            if is_prime(h * a + 1) and is_prime(h * b + 1) and gcd(a * b, h) == 1:
                pair = (h * a + 1, h * b + 1)
                break
        if pair:
            break
    out.append((f'common factor {h} of p-1 and q-1', *pair))
    p = next_prime(10 ** 9)
    q = next_prime(p + 300_000)
    out.append(('close primes near 1e9', p, q))
    return out


def kappa(exponent, p, q):
    """Probability that a uniform unit has order dividing `exponent`."""
    return gcd(exponent, p - 1) * gcd(exponent, q - 1) / ((p - 1) * (q - 1))


def section1():
    print('\nS1  public data about d=(p+q-2)/2, E=(N-1)/2')
    rng = Random(2026)
    for name, p, q in fixtures():
        n, e, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
        phi = (p - 1) * (q - 1)
        assert e - d == phi // 2 and q <= 2 * p
        assert all(pow(u, e, n) == pow(u, d, n) for u in (unit(rng, n) for _ in range(40)))
        d0, w = public_box(p, q)
        assert d0 <= d <= d0 + w
        k2 = v2(phi) - 1
        assert d % (1 << k2) == e % (1 << k2) and d % (1 << (k2 + 1)) != e % (1 << (k2 + 1))
        m3 = max([3 ** j for j in range(1, 12) if phi % 3 ** j == 0] + [1])
        assert d % m3 == e % m3
        print(f'  {name}: {n.bit_length()} bits; d-D0={d - d0} in [0,{w}]; '
              f'd=E mod 2^{k2} and not mod 2^{k2 + 1}; d=E mod 3^{round(log(m3, 3))}')
    print('  every fixture: u^E=u^d on 40 random units; d in the public box; d=E mod m for m | phi(N)/2')


def section2():
    print('\nS2  kappa(k)=Pr_g[ord(g) | E-k], exact over all units of 257*263')
    p, q = 257, 263
    n, e, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
    units = [g for g in range(1, n) if gcd(g, n) == 1]
    d0 = public_box(p, q)[0]
    probes = sorted({d, d + 1, d + 2, d + 4, d + 6, d0, d0 + 1, (e - d) // 4, (e - d) // 2})
    for k in probes:
        exact = sum(pow(g, e - k, n) == 1 for g in units) / len(units)
        formula = kappa(e - k, p, q)
        assert abs(exact - formula) < 1e-12
        assert formula <= (k - d) ** 2 / ((p - 1) * (q - 1)) or k == d
        print(f'  k={k:>8} (k-D0={k - d0:>6}): exact {exact:.6f}  formula {formula:.6f}')
    assert kappa(e - d, p, q) == 1
    _, hp, hq = fixtures()[3]
    n, e, d = hp * hq, (hp * hq - 1) // 2, (hp + hq - 2) // 2
    h = gcd(hp - 1, hq - 1)
    assert (d - e) % h == 0 and kappa(e - d, hp, hq) == 1
    print(f'  common-factor fixture N={n}: h=gcd(p-1,q-1)={h}, h | phi(N)/2, d=E mod h; '
          f'kappa(d)=1, kappa(d+h)={kappa(e - d - h, hp, hq):.5f}, kappa(d+h+1)={kappa(e - d - h - 1, hp, hq):.6f}')


def e_bisect(n, e, d0, width, smin, term, m, rng):
    """Keep an interval containing w=d-D0.  A threshold t is judged by the mean of
    m fresh-base values term(g, g^(E-D0-t) mod N, t); positive means w>t."""
    a, b, calls, steps = 0, width, 0, 0
    while b - a > 4 * smin:
        lo, hi = a + (b - a) // 4, a + 3 * (b - a) // 4
        t = rng.randint(lo, hi) if hi > lo else lo
        acc = 0.0
        for _ in range(m):
            g = unit(rng, n)
            acc += term(g, pow(g, e - d0 - t, n), t)
        calls += m
        if acc >= 0:
            a = t - smin
        else:
            b = t + smin
        steps += 1
        assert steps < 100000
    return a - smin, b + smin, calls, steps


def finish(n, d0, a, b):
    for w in range(max(0, a), b + 1):
        c = d0 + w + 1
        s = isqrt(c * c - n)
        if s * s == c * c - n and 1 < c - s < n:
            return c - s, c + s
    return None


def section3():
    print('\nS3  E-bisect with oracle-supplied sign statistics (balanced 20-bit primes)')
    rng = Random(7)
    p, q = fixtures()[0][1:]
    n, e, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
    d0, wmax = public_box(p, q)
    w = d - d0
    levels = int(log(wmax) / log(20 / 19)) + 2
    print(f'  N={p}*{q}, D0={d0}, public width W={wmax}, true w=d-D0={w}, threshold bound {levels}')
    oracles = (
        ('exact sign', 1.0, 150, lambda rng, w: lambda g, y, t: 1.0 if w > t else -1.0),
        ('sign flipped with probability 1/4', .5, 150, lambda rng, w: (
            lambda g, y, t: (1.0 if w > t else -1.0) * (-1 if rng.random() < .25 else 1))),
        ('10% of bases answer, the rest are random signs', .1, 40, lambda rng, w: (
            lambda g, y, t: (1.0 if w > t else -1.0) if rng.random() < .1 else rng.choice((-1.0, 1.0)))))
    for label, margin, trials, maker in oracles:
        m = int(2 * margin ** -2 * log(20 * levels)) + 1
        ok, calls, steps = 0, [], []
        for _ in range(trials):
            a, b, c, s = e_bisect(n, e, d0, wmax, 1, maker(rng, w), m, rng)
            ok += a <= w <= b and finish(n, d0, a, b) == (p, q)
            calls.append(c)
            steps.append(s)
        print(f'  {label}: m={m} bases per threshold, recovered the factors in {ok} of {trials} trials; '
              f'mean {sum(calls) / trials:.0f} evaluations over {sum(steps) / trials:.1f} thresholds')
        assert ok == trials
    p, q = fixtures()[4][1:]
    n, e, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
    d0, _ = public_box(p, q)
    w, t = d - d0, 64
    assert 1 <= w <= t
    cache = {}

    def table_term(g, y, t_):
        if g not in cache:
            cache.clear()
            cache[g] = {pow(g, j, n): (1.0 if j > 0 else -1.0) for j in range(1, t + 1)}
            cache[g].update({pow(g, -j, n): -1.0 for j in range(1, t + 1)})
            cache[g][1] = -1.0
        return cache[g].get(y, 0.0)

    a, b, c, s = e_bisect(n, e, d0, t, 1, table_term, 1, rng)
    assert finish(n, d0, a, b) == (p, q)
    print(f'  real predictor, baby-step sign table of {2 * t} entries: close primes near 1e9, '
          f'w={w}, {c} evaluations, {s} thresholds, factors verified')


def section4():
    print('\nS4  certificate barrier: one random giant step against a t-entry table')
    rng = Random(5)
    for t in (16, 64, 256, 1024):
        b = t * 4096
        hits = 0
        for _ in range(40000):
            v = rng.randrange(b // 4, b // 2)          # positive short logarithms
            hits += abs(v - rng.randrange((b + t - 1) // t) * t) <= t
        expect = 2 * t / b
        assert abs(hits / 40000 - expect) < 4 * (expect / 40000) ** .5
        print(f'  table {t:>4} per side, range B=2^{b.bit_length() - 1}: acceptance {hits / 40000:.5f}, '
              f'2t/B={expect:.5f}: a sign gap epsilon needs about epsilon*B/2 table entries')


def section5():
    print('\nS5  cross-base profiles Phi(v)=E_g[T_g(g^v)] at the short-log scale')
    worst = (0.0, None)
    big = {True: 0, False: 0}
    for seed, bits, ratio, m in ((21, 20, 1.37, 1024), (22, 26, 1.5, 768), (23, 26, 1.5, 768), (24, 26, 1.5, 768)):
        rng = Random(seed)
        p = next_prime(rng.randrange(1 << (bits - 1), 1 << bits))
        q = next_prime(int(p * ratio) + rng.randrange(p // 128))
        assert p < q <= 2 * p
        n, e, d = p * q, (p * q - 1) // 2, (p + q - 2) // 2
        d0, w = public_box(p, q)
        assert d0 <= d <= d0 + w
        nb = n.bit_length()
        fixed = ('half', 'size', 'popc', 'lowb', 'jac', 'jac1')
        names = fixed + ('jacg', 'jacx', 'jacE', 'desc', 'digit', 'step', 'descx', 'popcx')
        k = 48
        vals = [[rng.randrange(lo, hi + 1) for _ in range(k)]
                for lo, hi in ((w // 2, w), (w // 128, w // 64), (w, 3 * w // 2))]
        acc = {nm: [[0.0, 0.0] for _ in range(3)] for nm in names}
        for _ in range(m):
            g = unit(rng, n)
            gi, x = pow(g, -1, n), pow(g, e, n)
            rows = []
            for si in range(3):
                row = []
                for v in vals[si]:
                    for sign in ((1,) if si == 2 else (1, -1)):
                        y = pow(g if sign > 0 else gi, v, n)
                        gy, xy = g * y % n, x * y % n
                        row.append({
                            'half': 1.0 if 2 * y < n else -1.0, 'size': 2.0 * y / (n - 1) - 1.0,
                            'popc': 2.0 * y.bit_count() / nb - 1.0, 'lowb': (y % 256) / 127.5 - 1.0,
                            'jac': float(jacobi(y, n)), 'jac1': float(jacobi(y + 1, n)),
                            'jacg': float(jacobi((y + g) % n, n)), 'jacx': float(jacobi((y + x) % n, n)),
                            'jacE': float(jacobi((y * x + 1) % n, n)),
                            'desc': 1.0 if gy < y else -1.0,
                            'digit': 1.0 if (g * y // n) % 2 == 0 else -1.0,
                            'step': (gy - y) / n, 'descx': 1.0 if xy < y else -1.0,
                            'popcx': max(-1.0, min(1.0, 6 * (xy.bit_count() - y.bit_count()) / nb))})
                rows.append(row)
            for nm in names:
                for si in range(3):
                    for i in range(k):
                        z = (rows[si][2 * i][nm] - rows[si][2 * i + 1][nm]) if si < 2 else \
                            (rows[2][i][nm] - rows[0][2 * i][nm])
                        acc[nm][si][0] += z
                        acc[nm][si][1] += z * z
        print(f'  N={p}*{q} ({nb} bits), D0={d0}, W={w}, {m} random bases, {k} values per cell')
        print('    score   type      sign: W/2..W minus -W..-W/2     sign: W/128..W/64, negated   adjacent: [W,3W/2] minus [W/2,W]')
        for nm in names:
            cells = []
            for si in range(3):
                s, c = acc[nm][si], m * k
                mean = s[0] / c
                var = max(0.0, (s[1] - c * mean * mean) / (c - 1))
                z = mean / (var / c) ** .5 if var > 0 else 0.0
                cells.append(z)
                if nm not in fixed and abs(z) > abs(worst[0]):
                    worst = (z, (nm, nb, si))
                if nm not in fixed:
                    big[abs(z) > 3] += 1
            print(f'    {nm:<6}  {"fixed" if nm in fixed else "g-aware"}   '
                  + ''.join(f'   {z:+6.2f}                       ' for z in cells))
    print(f'  entries are z-scores of the contrast; among {sum(big.values())} generator-aware cells, '
          f'{big[True]} have |z|>3; largest |z| {abs(worst[0]):.2f} at score, bits, cell {worst[1]}')
    p, q = 257, 263
    nn = p * q
    units = [g for g in range(1, nn) if gcd(g, nn) == 1]
    for v in (3, 100, 1000):
        for fn in (lambda y: 2 * y < nn, lambda y: jacobi(y + 1, nn),
                   lambda y: y.bit_count(), lambda y: y % 256):
            assert sum(fn(pow(g, v, nn)) for g in units) == sum(fn(pow(g, -v, nn)) for g in units)
    print('  fixed scores: exact evenness Phi(v)=Phi(-v) on all 67072 units of 257*263 at v in (3,100,1000)')


def section6():
    print('\nS6  the order theorem at short-log width H=W')
    for name, p, q in fixtures()[:3]:
        n, r = p * q, (p - 1) * (q - 1) // 2
        w = public_box(p, q)[1]
        big = 8 * (r // w + 1) ** 2 * n.bit_length() ** 4     # J at epsilon=n^-2
        assert big > r
        print(f'  {name}: r<={r:.1e}, H={w:.1e}, numerator bound J>={big:.1e}: no control of the numerator')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    section1()
    section2()
    section3()
    section4()
    section5()
    section6()
    print('\nALL PASS')
