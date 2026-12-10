#!/usr/bin/env python3
"""Standalone fixture for log/2026-12-06-retained-phase-inventor.md (wave 2026-12-06).

Python >= 3.8, standard library only, deterministic seed 20261206.
    python3 checks/retained_phase_inventor_dec06.py

Toy semiprime N = 1009*1013 = 1022117, H = isqrt(N) = 1010.  The "sampler" is emulated
by its idealized law: a uniform label and an independent uniform root (the proved
sampler is close to that law in total variation).  Quantities marked MC are Monte
Carlo; everything else is exact integer arithmetic.

Sections
  A  predictor <-> per-center root list-decoder <-> roots of unity (equivalence fixture)
  B  target choice: odd-exponent relations arise only through fresh-label events
  C  algebraic frequency guesses: torus-degree bound
  D  genus versus class in the order of discriminant -7N (abelian data see only the genus)
"""
import math
import random
from collections import Counter

rng = random.Random(20261206)
TWO_PI = 2.0 * math.pi


def is_prime(n):
    if n < 2:
        return False
    for r in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % r == 0:
            return n == r
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def leg(a, r):
    """Legendre symbol (a/r) for prime r as +1, -1, 0."""
    t = pow(a % r, (r - 1) // 2, r)
    return 0 if t == 0 else (1 if t == 1 else -1)


def crt(a1, a2, r1, r2):
    """x = a1 mod r1, x = a2 mod r2."""
    return (a1 + r1 * (((a2 - a1) * pow(r1, -1, r2)) % r2)) % (r1 * r2)


def extgcd(a, b):
    if b == 0:
        return (1, 0) if a else (0, 0)
    x, y = extgcd(b, a % b)
    return (y, x - (a // b) * y)


# ---------------------------------------------------------------- the toy instance
p, q = 1009, 1013
assert is_prime(p) and is_prime(q)
N, H = p * q, math.isqrt(p * q)
SQRT = {}
for r in (p, q):
    t = {}
    for x in range(1, r):
        t.setdefault(x * x % r, x)
    SQRT[r] = t


def roots_of(a):
    rp, rq = SQRT[p][a % p], SQRT[q][a % q]
    return sorted({crt(rp, rq, p, q), crt(-rp, rq, p, q), crt(rp, -rq, p, q), crt(-rp, -rq, p, q)})


labels = [a for a in range(1, H + 1, 2) if math.gcd(a, N) == 1 and (a % p) in SQRT[p] and (a % q) in SQRT[q]]
L = len(labels)
ROOTS = {a: roots_of(a) for a in labels}
assert all(len(R) == 4 and all(r * r % N == a for r in R) for a, R in ROOTS.items())
print(f"N={N} p={p} q={q} H={H} L={L} (asymptotic prediction H*phi(N)/(8N) = {H * (p-1) * (q-1) / (8 * N):.1f})")


def M_of(A, k):
    """M_A(k) = 1/4 sum_{r in R_A} cos(2 pi k r / N), exact integer argument reduction."""
    return 0.25 * sum(math.cos(TWO_PI * ((k * r) % N) / N) for r in ROOTS[A])


# ---------------------------------------------------------------- Section A
print("\n== A. equivalence fixture ==")
draws = 40000
acc = 0.0
for _ in range(draws):
    A = rng.choice(labels); s = rng.choice(ROOTS[A]); k = rng.randrange(N)
    acc += M_of(A, k) * math.cos(TWO_PI * ((k * s) % N) / N)
opt = acc / draws
print(f"A1 optimal predictor P=M_A: correlation MC = {opt:.4f} (exact 1/4)")
assert abs(opt - 0.25) < 0.01

SQUARE = sorted(a for a in labels if math.isqrt(a) ** 2 == a)
PRIME = sorted(a for a in labels if is_prime(a))
c_of = {a: math.isqrt(a) for a in SQUARE}
exact_sq = len(SQUARE) / (4 * L)
acc = 0.0
for _ in range(draws):
    A = rng.choice(labels); s = rng.choice(ROOTS[A]); k = rng.randrange(N)
    P = math.cos(TWO_PI * ((k * c_of[A]) % N) / N) if A in c_of else 0.0
    acc += P * math.cos(TWO_PI * ((k * s) % N) / N)
print(f"A2 perfect-square predictor: {len(SQUARE)} square labels, correlation MC = {acc/draws:.5f}, exact |S|/(4L) = {exact_sq:.5f}")
assert abs(acc / draws - exact_sq) < 0.004
print(f"A3 prime labels: {len(PRIME)} of {L}; no prime label is a perfect square, so the only known cheap predictor has correlation exactly 0 on prime centers: "
      f"{all(math.isqrt(a) ** 2 != a for a in PRIME)}")

heavy = [h for h in range(1, N) if math.gcd(h, N) == 1 and h * h % N == 1]
print(f"A4 units h with h^2 = 1 mod N: {heavy}; mixed ones give gcd(h-1,N) = p or q: "
      f"{sorted({math.gcd(h - 1, N) for h in heavy if h not in (1, N - 1)}) == sorted([p, q])}")

# per-center list decoding from P_square: the Fourier support of P_A is {c, N-c} (a subset of R_A);
# an independent sampler root w at the same center then factors with probability 1/2.
proper = tot = 0
for A in SQUARE:
    c = c_of[A]
    support = [c, N - c]
    assert all(r * r % N == A for r in support)
    for _ in range(400):
        w = rng.choice(ROOTS[A]); tot += 1
        proper += any(1 < math.gcd(r - w, N) < N for r in support)
print(f"A5 per-center list decoding on square labels: gcd(r-w,N) proper for an independent uniform root w: {proper}/{tot} = {proper/tot:.3f} (expected 1/2)")
assert abs(proper / tot - 0.5) < 0.03


def Phat(A, x):
    """Fourier coefficient of P_square at frequency x: 1/2 [x = c_A] + 1/2 [x = -c_A]."""
    if A not in c_of:
        return 0.0
    c = c_of[A]
    return 0.5 * ((x % N) == c) + 0.5 * ((x % N) == N - c)


probes = heavy + [rng.randrange(1, N) for _ in range(20)]
for h in probes:
    val = sum(Phat(A, h * w % N) for A in labels for w in ROOTS[A]) / (4 * L)
    want = exact_sq if h in heavy else 0.0
    assert abs(val - want) < 1e-12, (h, val, want)
print(f"A6 exact Fourier coefficients of F_1(z)=E P(A,z w^-1) from the square predictor: {exact_sq:.5f} on the four roots of unity, 0 on 20 random units")

# ---------------------------------------------------------------- Section B
print("\n== B. target choice and fresh labels ==")
for h in (1, 2, 3, 5):
    g = math.gcd(h, p - 1) * math.gcd(h, q - 1)
    mult = Counter(pow(A, h, N) for A in labels)
    print(f"B1 exponent {h}: max #labels with A^{h} = fixed value = {max(mult.values())}, bound gcd(h,p-1)gcd(h,q-1) = {g} <= h^2 = {h*h}")
    assert max(mult.values()) <= g <= h * h

for h in (1, 3):
    pw = {A: pow(A, h, N) for A in labels}
    g = math.gcd(h, p - 1) * math.gcd(h, q - 1)
    mx = 0
    for _ in range(150):
        R = rng.randrange(1, N)
        cnt = 0
        for A in labels:
            need = (R * pow(A, -1, N)) % N
            cnt += sum(1 for B in labels if pw[B] == need)
        mx = max(mx, cnt)
    print(f"B2 two fresh labels, relation A*B^{h} = R with R fixed before both draws: max #pairs over 150 random R = {mx}, bound L*gcd(h,p-1)gcd(h,q-1) = {L*g}")
    assert mx <= L * g

# adaptive chain t_1 = 1, t_2 = A_1^{-1}: w_1^2 = A_1, w_2^2 = A_2/A_1.  An odd-exponent monomial
# relation is  (t_1 A_1)^{h1} (t_2 A_2)^{h2} = c^2  with c = A_1^alpha A_2^beta, |alpha|,|beta| <= 2,
# h in {-1,0,1}^2 with some odd h_i.  By the fresh-label lemma these occur at the collision rate.
trials = 20000
hits = coll = 0
powinv = {A: pow(A, -1, N) for A in labels}
for _ in range(trials):
    A1, A2 = rng.choice(labels), rng.choice(labels)
    coll += (A1 == A2)
    x1 = {e: pow(A1, e, N) for e in range(-2, 3)}
    x2 = {e: pow(A2, e, N) for e in range(-2, 3)}
    found = False
    for h1 in (-1, 0, 1):
        for h2 in (-1, 0, 1):
            if h1 % 2 == 0 and h2 % 2 == 0:
                continue
            lhs = x1[h1 - h2] * x2[h2] % N          # A1^{h1} (A2/A1)^{h2}
            for al in range(-2, 3):
                for be in range(-2, 3):
                    c2 = pow(A1, 2 * al, N) * pow(A2, 2 * be, N) % N
                    if c2 == lhs:
                        found = True
    hits += found
print(f"B3 adaptive chain t_2=A_1^(-1): odd-exponent monomial relation present in {hits}/{trials} = {hits/trials:.5f}; "
      f"label collisions A_2=A_1: {coll} = {coll/trials:.5f}; 1/L = {1/L:.5f}")
assert hits <= 12 * trials // L

# relations are exploitable once they exist: 9*25 = 225 with independent uniform roots.
ok = 0
reps = 20000
for _ in range(reps):
    s9, s25, s225 = (rng.choice(ROOTS[a]) for a in (9, 25, 225))
    ok += 1 < math.gcd(s9 * s25 - s225, N) < N
print(f"B4 given a multiplicative relation among labels (9*25=225), gcd(s9*s25-s225,N) is proper in {ok}/{reps} = {ok/reps:.3f} (expected 1/2); "
      f"the sampler prescribes none of them: hitting three fixed labels costs about (1/L)^3 = {(1/L)**3:.1e}")
assert abs(ok / reps - 0.5) < 0.02

# ---------------------------------------------------------------- Section C
print("\n== C. algebraic frequency guesses g with g(A)^2 = A ==")


def eval_laurent(coeffs, A):
    v = 0
    for e, c in coeffs.items():
        v += c * (pow(A, e, N) if e >= 0 else pow(A, -1, N) ** (-e))
    return v % N


GUESSES = [
    ("A^2", {2: 1}, 2),
    ("A^3", {3: 1}, 3),
    ("A^5", {5: 1}, 5),
    ("A^-1", {-1: 1}, 1),
    ("A^2+A+1", {2: 1, 1: 1, 0: 1}, 2),
    ("2A^3-A+1", {3: 2, 1: -1, 0: 1}, 3),
    ("1+A^-1", {0: 1, -1: 1}, 1),
    ("A+2+3A^-1", {1: 1, 0: 2, -1: 3}, 2),
]
for name, coeffs, d in GUESSES:
    cnt = sum(1 for A in labels if pow(eval_laurent(coeffs, A), 2, N) == A)
    bound = min((4 * d) ** 2, L)
    print(f"C  g={name:12s}: #labels with g(A) in R_A = {cnt:3d} <= min((4d)^2, L) = {bound:3d};  predictor cos(2 pi k g(A)/N) has correlation cnt/(4L) = {cnt/(4*L):.5f}")
    assert cnt <= bound

# ---------------------------------------------------------------- Section D
print("\n== D. genus versus class, order of discriminant D = -7N ==")
k = 7
D = -k * N
assert D % 4 == 1 and math.gcd(k, N) == 1


def reduce_form(a, b):
    a = abs(a)
    while True:
        b = ((b + a) % (2 * a)) - a          # -a <= b < a
        if b == -a:
            b = a
        c = (b * b - D) // (4 * a)
        if c < a or (c == a and b < 0):
            a, b = c, -b
        else:
            return (a, b, c)


def hnf2(vectors):
    """Hermite basis (a,0),(b,c) of the lattice spanned by integer 2-vectors."""
    g, coeffs = 0, [0] * len(vectors)
    for i, v in enumerate(vectors):
        u, w = extgcd(g, v[1])
        coeffs = [u * cf for cf in coeffs]
        coeffs[i] += w
        g = u * g + w * v[1]
    c = abs(g)
    if c == 0:
        a = 0
        for v in vectors:
            a = math.gcd(a, v[0])
        return (abs(a), 0, 0)
    x0 = sum(cf * v[0] for cf, v in zip(coeffs, vectors))
    if g < 0:                                               # the combination has y = g; use y = c > 0
        x0 = -x0
    a = 0
    for v in vectors:
        a = math.gcd(a, v[0] - (v[1] // c) * x0)
    a = abs(a)
    return (a, x0 % a, c)


def compose(f1, f2):
    """Product of the ideals aZ + ((-b+sqrt D)/2)Z of two forms of discriminant D, as a reduced form."""
    (a1, b1, _), (a2, b2, _) = f1, f2
    x1, x2 = -(b1 + 1) // 2, -(b2 + 1) // 2
    vecs = [(a1 * a2, 0), (a1 * x2, a1), (x1 * a2, a2),
            (x1 * x2 + (D - 1) // 4, x1 + x2 + 1)]      # omega^2 = omega + (D-1)/4
    a, b, c = hnf2(vecs)
    assert c and a % c == 0 and b % c == 0, "an ideal closed under omega has c | a and c | b"
    a, b = a // c, b // c                                  # divide out the principal factor (c)
    B = -2 * b - 1
    assert (B * B - D) % (4 * a) == 0
    return reduce_form(a, B)


reduced = []
for a in range(1, math.isqrt(-D // 3) + 2):
    for b in range(-a if a % 2 else -a + 1, a + 1, 2):      # odd b with -a <= b <= a
        if (b * b - D) % (4 * a) == 0:
            c = (b * b - D) // (4 * a)
            if (a < c and b > -a) or (a == c and b >= 0):   # reduced; [a,-a,c] duplicates [a,a,c]
                reduced.append((a, b, c))
hD = len(reduced)
squares = sorted({compose(f, f) for f in reduced})
sqset = set(squares)
ambiguous = [f for f in reduced if abs(f[1]) == f[0]]
print(f"D1 class number h(D) = {hD}; image of squaring (principal genus) has size {len(squares)} = h/4: {4*len(squares) == hD}; "
      f"ambiguous (order-2) forms [a,+-a,c]: {ambiguous} (a=1,7,k and the two hidden primes)")
assert 4 * len(squares) == hD and all(compose(f, f) in sqset for f in reduced)
assert sorted(f[0] for f in ambiguous) == sorted([1, k, p, q])

agree = tot = 0
for (a, b, c) in reduced:
    if math.gcd(a, k * N) != 1:
        continue
    tot += 1
    agree += ((a, b, c) in sqset) == (leg(a, p) == 1 and leg(a, q) == 1)
print(f"D2 genus theory on this order: a form lies in the principal genus iff its leading coefficient is a quadratic residue at both hidden primes: {agree}/{tot}")
assert agree == tot

lead = Counter(f[0] for f in reduced)
bad = checked = 0
for a in labels:
    if a % k == 0:
        continue
    checked += 1
    Rk = sum(1 for b in range(2 * a) if (b * b - D) % (4 * a) == 0)
    forms_a = [f for f in reduced if f[0] == a]
    if lead[a] != Rk or any(f not in sqset for f in forms_a):
        bad += 1
print(f"D3 for {checked} labels a (gcd(a,7N)=1): #reduced forms with leading coefficient a equals R_k(a) = #roots of D mod 4a, and all lie in the principal genus: {checked-bad}/{checked}")
assert bad == 0

prime_classes = set()
split = inert = 0
for l in PRIME:
    if l % k == 0:
        continue
    if leg(D % l, l) == 1:
        split += 1
        for b in range(2 * l):
            if (b * b - D) % (4 * l) == 0:
                f = reduce_form(l, b)
                assert f in sqset
                prime_classes.add(f)
    else:
        inert += 1
print(f"D4 prime labels: {split} split in the order, {inert} inert; their ideals occupy {len(prime_classes)} distinct classes "
      f"among the {len(squares)} classes of the principal genus")
print("\nall assertions passed")
