"""Run python3 checks/shor_gram_rank_probe.py. Integer-only classical construction.
Fixed base 2; first six safe primes above 2^(m-1), paired in increasing order, m=7,10,14,18.
Trial factors are used only to generate the fixtures and verify a returned gcd. Versions printed.
Compare every prefix of a lacunary Fourier dictionary to its cheap individual-power controls.
No seed. The output is a finite pilot, not a claim of asymptotic success.
"""
from math import gcd
from sys import version
import sympy as sp


def determinant(rows):
    # Fraction-free Bareiss over the integers, so no field assumption about N.
    m = [r[:] for r in rows]
    previous, sign = 1, 1
    for j in range(len(m)-1):
        i = next((i for i in range(j, len(m)) if m[i][j]), None)
        if i is None:
            return 0
        if i != j:
            m[i], m[j] = m[j], m[i]
            sign = -sign
        pivot = m[j][j]
        for i in range(j+1, len(m)):
            for k in range(j+1, len(m)):
                m[i][k] = (m[i][k]*pivot-m[i][j]*m[j][k])//previous
        previous = pivot
    return sign*m[-1][-1]


def scan(n, a):
    bits = n.bit_length()
    b = pow(a, 1 << bits, n)
    size = (bits-1).bit_length()+1
    exps = [0]+[1 << i for i in range(size-1)]
    ratios = [[pow(b, u-v, n) for v in exps] for u in exps]
    powers = [row[:] for row in ratios]
    gram = [[1]*size for _ in exps]
    raw = set()
    hits = []
    for j in range(1, bits+2):
        for i in range(size):
            for k in range(size):
                old = powers[i][k]
                gram[i][k] = gram[i][k]*(1+old) % n
                powers[i][k] = old*old % n
                if i != k:
                    for value in (ratios[i][k]-1, powers[i][k]-1, gram[i][k]):
                        g = gcd(n, value)
                        if 1 < g < n:
                            raw.add(g)
        for d in range(2, min(size, 1 << j)+1):
            g = gcd(n, determinant([row[:d] for row in gram[:d]]))
            if 1 < g < n:
                hits.append((j, d, g))
    return raw, hits


def safe_primes(bits):
    s = 1 << (bits-2)
    out = []
    while len(out) < 6:
        s = int(sp.nextprime(s))
        if sp.isprime(2*s+1):
            out.append(2*s+1)
    return out


def rank_three_fixture():
    p, q, L = 8423, 8543, 4096
    n = p*q
    w = pow(2, 1 << (n.bit_length()-1), n)
    # G(z) = z^(1-L) sum_{u<L} z^(2u); similarity by a diagonal matrix centers the window.
    def centered(z):
        ratio, total = z*z % n, 1
        for _ in range(L.bit_length()-1):
            total = total*(1+ratio) % n
            ratio = ratio*ratio % n
        return total*pow(z, 1-L, n) % n
    u, v = centered(w), centered(w*w % n)
    mat = [[L,u,v], [u,L,u], [v,u,L]]
    left, right = L-v, L*L+L*v-2*u*u
    assert determinant(mat) == left*right and gcd(n, left*right) == q
    assert any((mat[i][j]*mat[k][l]-mat[i][l]*mat[k][j]) % q
               for i,k in ((0,1),(0,2),(1,2)) for j,l in ((0,1),(0,2),(1,2)))
    print(f'3x3 centered Gram at L={L}: local ranks (3,2); two determinant-factor gcds {gcd(n,left)}, {gcd(n,right)}')


if __name__ == '__main__':
    print('Python', version.split()[0], 'SymPy', sp.__version__)
    assert determinant([[0,2,1],[2,1,0],[1,0,3]]) == -13
    for bits in (7,10,14,18):
        primes = safe_primes(bits)
        for p,q in zip(primes[::2], primes[1::2]):
            n = p*q
            raw, hits = scan(n, 2)
            assert raw <= {p, q} and all(g in (p,q) for _,_,g in hits)
            print(f'{p}*{q}: power/entry gcds={sorted(raw)}; first determinant split={hits[0] if hits else None}')
    rank_three_fixture()
    print('ALL PASS')
