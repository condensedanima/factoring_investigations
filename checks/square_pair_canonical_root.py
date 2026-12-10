"""Finite experiment: python3 checks/square_pair_canonical_root.py (Python 3, stdlib).

Where does a second root of one unit come from in a quadratic order of
discriminant D=-kN (D=1 mod 4, k squarefree)?  No seed is needed.

Seedless row: J is a random ideal class (hyperbola proposal), theta is a
shortest vector of J^2, a=N(theta)/N(J)^2 is the label (leading coefficient
of the reduced form of [J]^2), w=ev(theta)/N(J) with ev((1+sqrt D)/2)=1/2,
so w^2=a (mod N). The ideal-class population in this experiment is enumerated
and filtered by coprimality of its reduced representative's leading coefficient.
It is not a public-input polynomial-time class sampler.

E1 groups squares of classes up to inversion and compares their roots.
E2 counts pairs with equal rational square class. E3 compares independent
ideal draws, including draws with the same seed. Its replacement-prime test
does not apply a specified transporter to the old ideal and mask. E4 changes
the field. E5 counts the sampled classes whose square has a given leading
coefficient. None of these pair counts proves a general factoring time bound.
"""
from collections import Counter, defaultdict
from math import gcd, isqrt, prod
import random


def factors(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def egcd(a, b):
    old_r, r, old_s, s, old_t, t = a, b, 1, 0, 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return (old_r, old_s, old_t)


def inv(a, m):
    g, x, _ = egcd(a % m, m)
    assert g == 1
    return x % m


# ---------- definite forms of discriminant D (D = 1 mod 4) ----------
class Order:
    def __init__(self, k, N):
        assert (-k * N) % 4 == 1 and gcd(k, N) == 1
        self.k, self.N, self.D = k, N, -k * N

    def norm(self, th):
        x, y = th
        return x * x + x * y + y * y * (1 - self.D) // 4

    def ev(self, th):          # (1+sqrt D)/2 -> 1/2 ; as numerator over 2
        x, y = th
        return 2 * x + y

    def mul(self, t1, t2):
        x1, y1 = t1
        x2, y2 = t2
        c = (1 - self.D) // 4
        return (x1 * x2 - y1 * y2 * c, x1 * y2 + x2 * y1 + y1 * y2)

    def reduce(self, f):
        D = self.D
        a, b, c = f
        while True:
            if c < a or (c == a and b < 0):
                m = (b + c) // (2 * c)          # b' = -b mod 2c, in (-c, c]
                a, b, c = c, -b + 2 * m * c, a - m * b + m * m * c
                continue
            m = (a + b) // (2 * a)              # b in (-a, a]
            if m == 0:
                return (a, b, c)
            c += m * m * a - m * b
            b -= 2 * m * a

    def compose(self, f, g):
        """Ideal product, reduced: robust form of Dirichlet composition."""
        b1, b2 = self.ideal_basis(f), self.ideal_basis(g)
        L = self.lattice_basis([self.mul(u, v) for u in b1 for v in b2])
        (x1, y1), (x2, y2) = L
        n = abs(x1 * y2 - y1 * x2)
        assert n == f[0] * g[0]
        if x1 * y2 - y1 * x2 < 0:
            L = [L[0], (-L[1][0], -L[1][1])]
        v1, v2 = self.reduced_basis(L)
        if v1[0] * v2[1] - v1[1] * v2[0] < 0:
            v2 = (-v2[0], -v2[1])
        n1, n2 = self.norm(v1), self.norm(v2)
        b = self.norm((v1[0] + v2[0], v1[1] + v2[1])) - n1 - n2
        assert n1 % n == 0 and b % n == 0 and n2 % n == 0
        a, bb, c = n1 // n, b // n, n2 // n
        assert bb * bb - 4 * a * c == self.D
        return self.reduce((a, bb, c))

    def inverse(self, f):
        a, b, c = f
        return (a, -b, c) if -a < -b <= a else self.reduce((a, -b, c))

    def classes(self):
        D, out = self.D, []
        for a in range(1, isqrt(-D // 3) + 1):
            for b in range(-a + 1, a + 1):
                c = (b * b - D) // (4 * a)
                if (b * b - D) % (4 * a) == 0 and gcd(gcd(a, b), c) == 1:
                    out.append(self.reduce((a, b, c)))
        return sorted(set(out))

    def prime_form(self, l, s):                 # ideal above split l, b = s mod l
        assert (s * s - self.D) % (4 * l) == 0
        return (l, s, (s * s - self.D) // (4 * l))      # unreduced: norm stays l

    # ---------- ideals as lattices with basis (a, (b-1)/2 + w) ----------
    def ideal_basis(self, f):
        a, b, _ = f
        return [(a, 0), ((b - 1) // 2, 1)]


    def lattice_basis(self, gens):
        rows = [list(g) for g in gens if any(g)]
        basis = []
        for col in range(len(rows[0])):
            cand = [r for r in rows if r[col] and not any(r[:col])]
            if not cand:
                continue
            piv = cand[0]
            for r in cand[1:]:
                g, x, y = egcd(piv[col], r[col])
                newp = [x * i + y * j for i, j in zip(piv, r)]
                newr = [-(r[col] // g) * i + (piv[col] // g) * j for i, j in zip(piv, r)]
                piv[:] = newp
                r[:] = newr
            basis.append(piv)
        return [tuple(b) for b in basis]

    def reduced_basis(self, basis):
        v1, v2 = basis
        n1, n2 = self.norm(v1), self.norm(v2)
        if n2 < n1:
            v1, v2, n1, n2 = v2, v1, n2, n1
        while True:
            b = self.norm((v1[0] + v2[0], v1[1] + v2[1])) - n1 - n2      # Tr(v1 conj v2)
            if abs(b) <= n1:
                return v1, v2
            m = (b + n1) // (2 * n1)
            v2 = (v2[0] - m * v1[0], v2[1] - m * v1[1])
            n2 = self.norm(v2)
            if n2 < n1:
                v1, v2, n1, n2 = v2, v1, n2, n1

    def shortest(self, basis):
        return self.reduced_basis(basis)[0]

    def row(self, I, J, v=None):
        """Root of the unit a: w^2 = a (mod N).  Seed I (norm v^2 mod N) or none."""
        bI, bJ = self.ideal_basis(I), self.ideal_basis(J)
        gens = [self.mul(self.mul(u, x), y) for u in bI for x in bJ for y in bJ]
        L = self.lattice_basis(gens)
        th = self.shortest(L)
        a = self.norm(th) // (I[0] * J[0] * J[0])
        assert self.norm(th) == a * I[0] * J[0] * J[0]
        C = self.compose(I, self.compose(J, J))
        assert C[0] == a, (C, a)
        den = J[0] if v is None else J[0] * v
        w = self.ev(th) * inv(2 * den, self.N) % self.N
        # with a seed, I[0] = P = v^2 (mod N), so the unit is still a
        assert w * w % self.N == a % self.N
        return a, w, C, th


def squarefree_part(n):
    for p, e in factors(n).items():
        n //= p ** (e - e % 2)
    return n


def split(x, N):
    g = gcd(x % N, N)
    return 1 < g < N


def seed_prime(O, rng):
    """Prime P = v^2 (mod N) splitting in K; returns P, v and one prime ideal above P."""
    N, D = O.N, O.D
    while True:
        v = rng.randrange(2, N)
        if gcd(v, N) != 1:
            continue
        r = v * v % N
        for c in range(1, 40):
            P = r + c * N
            if is_prime(P):
                s = sqrt_mod(D % P, P)
                if s is not None:
                    b = s if s % 2 else P - s          # b odd, b^2 = D (mod 4P)
                    return P, v, O.prime_form(P, b)


def unit_forms(O):
    return [f for f in O.classes() if gcd(f[0], O.N) == 1]


def relations(rowsA, rowsB, N):
    """Count all ordered square relations and proper splits for a semiprime."""
    def counts(rows):
        labels, signs, norm = Counter(), Counter(), {}
        for a, w in rows:
            if a not in norm:
                s = squarefree_part(a)
                norm[a] = s, pow(isqrt(a // s), -1, N)
            s, inv_scale = norm[a]
            root = w * inv_scale % N
            labels[s] += 1
            signs[s, min(root, N-root)] += 1
        return labels, signs

    al, ar = counts(rowsA)
    bl, br = counts(rowsB)
    total = sum(n * bl[k] for k, n in al.items())
    trivial = sum(n * br[k] for k, n in ar.items())
    return total, total - trivial


def run(p, q, seed, nJ):
    N = p * q
    # squarefree k keeps D=-kN fundamental
    ks = [k for k in range(1, 15) if (-k * N) % 4 == 1 and gcd(k, N) == 1
          and all(e == 1 for e in factors(k).values())]
    k1, k2 = ks[0], ks[-1]
    rng = random.Random(seed)
    O = Order(k1, N)
    forms = unit_forms(O)
    h = len(O.classes())
    res = {"N": N, "k1": k1, "k2": k2, "h": h, "direct_factor_labels": 0}
    I0 = (1, 1, (1 - O.D) // 4)

    def rows(O, forms, n):
        out = []
        cache = {}
        I0 = (1, 1, (1 - O.D) // 4)
        while len(out) < n:
            J = rng.choice(forms)
            if J not in cache:
                cache[J] = O.row(I0, J)
            r = cache[J]
            a = r[0]
            if gcd(a, N) != 1:
                res["direct_factor_labels"] += 1
                continue
            out.append(r)
        return out

    # ---- E1/E2: seedless rows ----
    r1 = rows(O, forms, nJ)
    by_pair = defaultdict(list)
    for a, w, C, _ in r1:
        by_pair[min(C, O.inverse(C))].append((a, w))
    tot = same = viol = 0
    for lst in by_pair.values():
        count = len(lst) * (len(lst)-1) // 2
        tot += count
        by_label = Counter(a for a, _ in lst)
        viol += count - sum(m*(m-1)//2 for m in by_label.values())
        by_root = Counter(min(w, N-w) for _, w in lst)
        same += sum(m*(m-1)//2 for m in by_root.values())
    res["E1_same_class_pairs"] = tot
    res["E1_roots_equal_up_to_sign"] = same
    res["E1_label_mismatches"] = viol
    res["E2_same_field_square_relations,splits"] = relations([(a, w) for a, w, _, _ in r1],
                                                             [(a, w) for a, w, _, _ in r1], N)
    # ---- E3: seeded rows of the same class pair ----
    seeds = []
    while len(seeds) < 6:
        P, v, I = seed_prime(O, rng)
        if all(P != Q for Q, _, _ in seeds):
            seeds.append((P, v, I))
    srows = defaultdict(lambda: defaultdict(list))
    hits = 0
    per = max(4 * h, 400)
    for si, (P, v, I) in enumerate(seeds):
        for _ in range(per):
            J = rng.choice(forms)
            a, w, C, _ = O.row(I, J, v)
            if gcd(a, N) != 1:
                continue
            srows[min(C, O.inverse(C))][si].append((a, w))
            hits += 1
    within = cross = within_split = cross_split = 0
    for d in srows.values():
        for s1 in d:
            for s2 in d:
                if s2 < s1:
                    continue
                for (a1, w1) in d[s1]:
                    for (a2, w2) in d[s2]:
                        if a1 != a2:
                            continue
                        sp = int(split(w1 - w2, N) or split(w1 + w2, N))
                        if s1 == s2:
                            within += 1
                            within_split += sp
                        else:
                            cross += 1
                            cross_split += sp
    res["E3_rows"] = hits
    res["E3_pairs_same_seed,splits"] = (within, within_split)
    res["E3_pairs_diff_seed,splits"] = (cross, cross_split)
    res["E1_pair_rate"] = round(tot / (nJ * (nJ - 1) / 2), 5)
    sq = {O.compose(f, f) for f in O.classes()}
    self_inverse = sum(O.reduce(O.inverse(f)) == f for f in sq)
    res["uniform_full_group_up_to_inverse_rate"] = (2*len(sq)-self_inverse)/len(sq)**2
    # Independently drawn J and masks at a second prime in the seed's class.
    c0 = O.reduce(seeds[0][2])
    want = (c0, O.inverse(c0))
    tr_tot = tr_split = tries = 0
    while tr_tot < 40 and tries < 4000:
        tries += 1
        P, v, I = seed_prime(O, rng)
        if O.reduce(I) not in want or P == seeds[0][0]:
            continue
        for _ in range(per):
            J = rng.choice(forms)
            a, w, C, _ = O.row(I, J, v)
            for (a2, w2) in srows[min(C, O.inverse(C))][0]:
                if a2 == a:
                    tr_tot += 1
                    tr_split += int(split(w - w2, N) or split(w + w2, N))
    res["E3_independently_resampled_rows,splits"] = (tr_tot, tr_split)
    # ---- E4: the other field, seedless on both sides ----
    O2 = Order(k2, N)
    f2 = unit_forms(O2)
    r2 = rows(O2, f2, nJ)
    lab1 = [(a, w) for a, w, _, _ in r1]
    lab2 = [(a, w) for a, w, _, _ in r2]
    res["E4_cross_field_relations,splits"] = relations(lab1, lab2, N)
    res["E4_cross_field_equal_prime,splits"] = relations(
        [(a, w) for a, w in lab1 if is_prime(a)], [(a, w) for a, w in lab2 if is_prime(a)], N)
    res["E4_same_field_2_relations,splits"] = relations(lab2, lab2, N)
    # The target is selected from the first field's observed labels.
    target = next(a for a in sorted(set(a for a, _, _, _ in r1)) if is_prime(a) and a > 20)
    hits = sum(O.compose(J, J)[0] == target for J in forms)
    assert hits > 0
    res["E5_prescribed_label"] = target
    res["E5_exact_hits,population"] = hits, len(forms)
    return res


if __name__ == "__main__":
    for (p, q, sd, nJ) in [(101, 103, 1, 6000), (151, 157, 2, 12000), (211, 223, 3, 16000)]:
        print(run(p, q, sd, nJ))
