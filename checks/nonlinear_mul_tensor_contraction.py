"""Finite controls for Appendix D wire deformation, CRT cuts, and the FFT carry layer.
Run with python3; only the standard library is needed. Not a factoring-time benchmark.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from platform import python_implementation, python_version
from random import Random


def v2(x):
    assert x != 0
    return (x & -x).bit_length() - 1


def residue(x, modulus):
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def bit(x, i):
    return (x >> i) & 1


def pack(word, ports):
    return sum(bit(word, j) << e for j, e in enumerate(ports))


def add_term(terms, key, delta, modulus):
    value = (terms.get(key, 0) + delta) % modulus
    if value:
        terms[key] = value
    else:
        terms.pop(key, None)


# Two range vertices (rows); two modular-product vertices (columns). Group R_a
# with C_19 and R_b with C_17. Slots in a crossing packet have opposite label
# orientations on even and odd positions, as in Lemma D.3, coordinate i=0.
L = 4
primes = (17, 19)
w = 5
rows = [tuple(range(g * 2 * w, (g + 1) * 2 * w)) for g in range(2)]
M = sum(map(len, rows))
cols = [tuple(rows[g][j * w + k] for g in range(2) for k in range(w)) for j in (1, 0)]
order = (4, 1, 2, 3, 0)
packets = []
for start in range(0, w, 2):
    packet = []
    for pos in range(4):
        g, k = pos % 2, start + pos // 2
        if k < w:
            packet.append((pos, rows[g][g * w + order[k]]))
    packets.append(packet)
for g in range(2):
    for start in range(0, w, L):
        packets.append([(k - start, rows[g][(1 - g) * w + order[k]])
                        for k in range(start, min(start + L, w))])
assert sorted(e for packet in packets for _, e in packet) == list(range(M))
row_group = [e // (2 * w) for e in range(M)]
col_group = [next(g for g, ports in enumerate(cols) if e in ports) for e in range(M)]


def arithmetic_tables(n):
    a_ranges = (range(8, 12), range(12, 16))
    rt = [[pack((a % 17) + ((a % 19) << w), ports) for a in interval]
          for ports, interval in zip(rows, a_ranges)]
    ct = [[pack(a + (b << w), ports) for a in range(p) for b in range(p)
           if a * b % p == n % p] for ports, p in zip(cols, reversed(primes))]
    return rt, ct


def cnf_tables(seed):
    # Forty distinct-variable 3-clauses per vertex. Each forbids one pattern
    # other than 111, so all four predicates accept the same all-ones assignment.
    rnd = Random(seed)
    tables = []
    for ports in rows + cols:
        clauses = []
        for _ in range(40):
            vs = rnd.sample(range(len(ports)), 3)
            mask = sum(1 << j for j in vs)
            forbidden = pack(rnd.randrange(7), vs)
            clauses.append((mask, forbidden))
        tables.append([pack(x, ports) for x in range(1 << len(ports))
                       if all(x & mask != bad for mask, bad in clauses)])
    return tables[:2], tables[2:]


def cauchy(T):
    grid = range(-L, L)
    den = prod(-z for z in grid if z)
    common = Fraction(prod(T - z for z in grid), den)
    weights = {d: Fraction(prod(T - z for z in grid if z != d), den)
               for d in range(1 - L, L)}
    return common, weights


def kernel(precision, newton):
    modulus = 1 << precision
    t, zeta = 1, 1
    T = t + 2 * L * zeta
    common, weights = cauchy(T)
    _, at_zero = cauchy(0)
    _, at_node = cauchy(t)
    assert all(c == int(d == 0) for d, c in at_zero.items())
    direct = [[] for _ in range(M)]
    local = [[] for _ in range(M)]
    incoming = [[] for _ in range(M)]
    modes = []  # (source bit/moment pairs, lower bound on coefficient valuation)
    for packet in packets:
        for x, e in packet:
            for y, f in packet:
                c = residue(weights[y - x], modulus)
                direct[e].append((f, c))
                if row_group[e] == col_group[f]:
                    local[e].append((f, c))
                else:
                    assert at_node[y - x] == 0 and (x - y) % 2 == 0
        for y0 in range(2):
            tile = [(y // 2, f) for y, f in packet if y % 2 == y0]
            if not tile:
                continue
            targets = [(x, e) for x, e in packet if row_group[e] != col_group[tile[0][1]]]
            if not targets:
                continue
            reconstructed = {(e, f): 0 for _, e in targets for _, f in tile}
            order_limit = 1 + max(j for j, _ in tile) if newton else precision - 1
            for b in range(order_limit):
                js = [(f, comb(j, b) if newton else j**b) for j, f in tile]
                js = [(f, c) for f, c in js if c]
                terms = []
                for x, e in targets:
                    d0 = T - y0 + x
                    if newton:
                        c = common * (2**b * factorial(b)) / prod(d0-2*m for m in range(b+1))
                    else:
                        c = common / d0 * Fraction(2, d0)**b  # (D.12)
                    c = residue(c, modulus)
                    assert c % (1 << (b + 1)) == 0
                    for f, jb in js:
                        reconstructed[e, f] += c * jb
                    if c and js:
                        terms.append((e, c))
                if terms:
                    for e, c in terms:
                        incoming[e].append((len(modes), c))
                    modes.append((js, min(v2(c) for _, c in terms)))
            for x, e in targets:
                for j, f in tile:
                    assert reconstructed[e, f] % modulus == residue(weights[y0 + 2*j - x], modulus)
    return direct, local, incoming, modes


def linear(form, x):
    return sum(c for e, c in form if bit(x, e))


def direct_f(rt, ct, direct, modulus):
    count = total = top_sum = 0
    masks = [sum(1 << e for e in ports) for ports in rows]
    allowed = list(map(set, rt))
    for x0, x1 in product(*ct):
        x = x0 | x1
        count += all(x & mask in support for mask, support in zip(masks, allowed))
        top_sum += prod(sum(bit(x, f) for _, f in pk)**len(pk) for pk in packets)
        s = [linear(form, x) % modulus for form in direct]
        value = 1
        for ports, support in zip(rows, rt):
            value *= sum(prod(s[e] if bit(y, e) else 1 - s[e] for e in ports) for y in support)
            value %= modulus
        total += value
    # Top coefficient of (D.8), times C'(0)^M; nonzero certifies rational degree.
    top = top_sum * prod(sum((-1)**(len(ports) - y.bit_count()) for y in support)
                         for ports, support in zip(rows, rt))
    return count, total % modulus, top


def grouped_f(rt, ct, local, incoming, modes, precision):
    # For fixed local X_g, sum the target mode coefficients over allowed Y_g.
    modulus = 1 << precision
    parts, keys = [], []
    for g, (ports, support) in enumerate(zip(rows, rt)):
        states, union = [], set()
        for x in ct[g]:
            constants = {e: linear(local[e], x) % modulus for e in ports}
            combined = {}
            for y in support:
                poly = {(): 1}
                for e in ports:
                    sgn = 1 if bit(y, e) else -1
                    const = int(sgn < 0) + sgn * constants[e]
                    new = {}
                    for k, c in poly.items():
                        add_term(new, k, const * c, modulus)
                        for j, a in incoming[e]:
                            if (c * a) % modulus:
                                add_term(new, tuple(sorted((*k, j))), sgn * c * a, modulus)
                    poly = new
                for k, c in poly.items():
                    add_term(combined, k, c, modulus)
            states.append((combined, [linear(js, x) for js, _ in modes]))
            union.update(combined)
        parts.append(states)
        keys.append(sorted(union))
    # Child Z_g,beta = its incoming coefficient times source moments, summed
    # over local X. The two children use opposite incoming/outgoing tuples.
    children = []
    for g in range(2):
        child = {}
        for used_in, moments in parts[g]:
            for out in keys[1-g]:
                v = prod(moments[j] for j in out) % modulus
                if v:
                    for inc, c in used_in.items():
                        add_term(child, (inc, out), c * v, modulus)
        children.append(child)
    total = nonzero = 0
    for (inc, out), c in children[0].items():
        term = c * children[1].get((out, inc), 0) % modulus
        if term:
            assert sum(modes[j][1] for j in inc + out) < precision
            nonzero += 1
            total += term
    return total % modulus, [len(k) for k in keys], nonzero


def packet_checks():
    cases = [('N=143', arithmetic_tables(143)), ('N=149', arithmetic_tables(149)),
             ('3CNF', cnf_tables(20261209))]
    a, u, p = 2, 1, 1
    h = (3*M + u-1)//u
    node_p = p + 8*h*L + 8*M*(a+1)
    for precision, newton in [(9, False), (16, False), (16, True), (node_p, True)]:
        direct, local, incoming, modes = kernel(precision, newton)
        print(f'D.7/12/16: M={M} L={L} t=1 zeta=1 p={precision}',
              'Newton' if newton else 'powers', f'live_modes={len(modes)}')
        print('table row_nnz col_nnz F(0) deg_Q(T) F(9)_low16 incoming_support nonzero_beta')
        for label, (rt, ct) in cases:
            count, value, top = direct_f(rt, ct, direct, 1 << precision)
            got, supports, nonzero = grouped_f(rt, ct, local, incoming, modes, precision)
            assert got == value  # all precision bits, not just the displayed low bits
            if label == '3CNF':
                assert count > 0
            else:
                assert count == int(label == 'N=143')
            assert top, 'top coefficient required for this finite degree certificate'
            print(label, list(map(len, rt)), list(map(len, ct)), count, M*(2*L-1),
                  value % 65536, supports, nonzero)


def smith_exponents(matrix):
    def val(c):
        return v2(c.numerator) - v2(c.denominator)
    exponents = []
    while matrix:
        _, r, s = min((val(c), i, j) for i, row in enumerate(matrix)
                      for j, c in enumerate(row) if c)
        matrix[0], matrix[r] = matrix[r], matrix[0]
        for row in matrix:
            row[0], row[s] = row[s], row[0]
        pivot = matrix[0][0]
        exponents.append(val(pivot))
        matrix = [[c-row[0]*d/pivot for c, d in zip(row[1:], matrix[0][1:])]
                  for row in matrix[1:]]
    return exponents


def smith_checks():
    length = 16
    grid = range(-length, length)
    print('crossing tile: L i x0 y0 Smith valuations')
    for i, x0, y0 in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 0, 0)]:
        step = 1 << (i+1)
        t = (1 << i) + 2*length
        gamma = Fraction(prod(t-q for q in grid), prod(-q for q in grid if q))
        delta = t+x0-y0
        v = v2(delta)
        kappa = v2(gamma.numerator) - v2(gamma.denominator) - v
        width = length//step
        measured = smith_exponents([[gamma/(delta + step*(k-j)) for j in range(width)]
                                    for k in range(width)])
        assert measured == [kappa + 2*j*(i+1-v) + 2*v2(factorial(j)) for j in range(width)]
        print(length, i, x0, y0, measured)


def gf2_rank(rows_as_bits):
    pivots = {}
    for x in rows_as_bits:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def next_prime(n):
    while True:
        n += 1
        if all(n % j for j in range(2, isqrt(n) + 1)):
            return n


def crt_checks():
    print('CRT: bits N Q small:large E:Delta |I| unit_candidates rank_F2 final_hits')
    for semiprime in (11*13, 53*59, 241*251, 1009*1013):
        for n in (semiprime, next_prime(semiprime)):
            primes_used = []
            q, p = 1, 17
            while q <= n:
                assert n % p
                primes_used.append(p)
                q *= p
                p = next_prime(p)
            small = max(d for m in range(1 << len(primes_used))
                        if (d := prod(p for j, p in enumerate(primes_used) if bit(m, j))) <= isqrt(q))
            large = q // small
            hi = isqrt(n)
            lo = 1 << (hi.bit_length() - 1)
            jlo, jhi = (n + hi - 1) // hi, n // lo
            assert hi*jhi < 2*n and n < q and jhi < q
            table, num, hits = {}, 0, []
            for a in range(lo, hi + 1):
                if gcd(a, q) == 1:
                    num += 1
                    b = n * pow(a, -1, q) % q
                    if jlo <= b <= jhi:
                        assert a*b == n
                        hits.append(a)
                    # b mod each block is determined by a mod that block.
                    r, c = a % small, a % large
                    table[r] = table.get(r, 0) | (1 << c)
            rank = gf2_rank(table.values())
            assert hi-lo+1 <= large and rank == len(table)
            assert hits == [a for a in range(lo, hi+1) if n % a == 0]
            widths = [(p-1).bit_length() for p in primes_used]
            W = sum(widths)
            print(n.bit_length(), n, q, f'{small}:{large}', f'{2*W}:{max(W, 2*max(widths))}',
                  hi-lo+1, num, rank, hits)


def fft_carry_checks():
    print('Akshima carry suffix: bits J k L h fixed_bins log2(box_size)')
    for n in (143, 149, 1009*1013, (1 << 59) + 1, (1 << 127) - 1, (1 << 511) + 1,
              (1 << 1023) + 1):
        d = n.bit_length()
        J = 1
        while J*J < 64*(d+1):
            J *= 2
        k, Q = J//4, (1 << J) + 1
        B = 1 << k
        m = (d+k-1)//k
        h, Lf = m-1, 1 << (2*m-1).bit_length()
        om = pow(2, 2*J//Lf, Q)
        zz = [(n >> (k*j)) & (B-1) for j in range(m)]
        base = [0] + [1]*h + [0]
        variants = [base, [0]*(h+2)]
        for j in range(1, h):
            for end in (2, B//2):
                v = base.copy()
                v[j] = end
                variants.append(v)
        specs = []
        for carry in variants:
            c = [z + B*carry[i+1] - carry[i] for i, z in enumerate(zz)]
            assert all(0 <= x <= (B-1)**2 < Q for x in c)
            assert sum(x << (k*i) for i, x in enumerate(c)) == n
            specs.append([sum(x * pow(om, j*i, Q) for i, x in enumerate(c)) % Q for j in range(Lf)])
        for j in range(Lf):
            x = pow(om, j, Q)
            assert x == B or gcd(B-x, Q) == 1
        fixed = [j for j in range(Lf) if all(f[j] == specs[0][j] for f in specs)]
        expected = [j for j in range(Lf) if pow(om, j, Q) == B] if h else list(range(Lf))
        assert fixed == expected
        print(d, J, k, Lf, h, fixed, (k-1)*max(0, h-1))


if __name__ == '__main__':
    print(python_implementation(), python_version(), '(standard library only)')
    packet_checks()
    smith_checks()
    crt_checks()
    fft_carry_checks()
    print('all exact checks passed')
