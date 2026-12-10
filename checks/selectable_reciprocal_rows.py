"""Deterministic public CRT row, Gauss queries and all signed square products.

Run: python3 checks/selectable_reciprocal_rows.py [odd-composite-N [query-count]]
Standard library, Python >=3.9. The controls exercise complementary CRT signs,
nonhorizontal Gauss minima, early factor exits, and mixed three-row and signed
relations. They do not test an asymptotic success probability. See the proof
and finite-parameter convention in log/2026-12-07-selectable-reciprocal-rows.md.
"""
from dataclasses import dataclass
from itertools import count
from math import gcd, isqrt
from platform import python_version
import sys

from near_square_all_rows import coprimes, decompose
from near_square_rank_wave2 import check_dependencies, is_prime, rank
from paired_ideal_coupling_dec05 import crt, shortest


@dataclass(frozen=True)
class Factor:
    value: int
    source: str


@dataclass(frozen=True)
class Row:
    n: int
    D: int
    r: int
    k: int
    m: int
    a: int
    h: int
    b: int
    c: int
    primes: tuple
    M: int
    zinv: int
    bases: tuple
    flips: tuple
    shift: int

    def slope(self, mask, *, crossed=True):
        if not 0 <= mask < (1 << len(self.flips)):
            raise ValueError('word does not fit the stored sign primes')
        v = self.bases[crossed]
        while mask:
            bit = mask & -mask
            v += self.flips[bit.bit_length()-1]
            mask ^= bit
        return v % self.M

    def query(self, mask, *, crossed=True):
        v = self.slope(mask, crossed=crossed)
        x, y = shortest(self.M, v, self.D)
        e, rem = divmod(x*x-self.D*y*y, self.M)
        assert not rem and e and y and (x-v*y) % self.M == 0
        assert 3*(x*x+self.D*y*y)**2 <= 4*self.M**2*self.D
        w = x*self.zinv % self.n
        assert w*w % self.n == e % self.n
        g = gcd(e, self.n)
        if g != 1:
            assert g < self.n  # |e| < N by the setup guard
            return Factor(g, 'reduced norm')
        return w, e


def hensel_one(value, p, target):
    """Lift 1 mod odd p to a root at a specified power of p."""
    v, modulus = 1, p
    while modulus < target:
        step = min(modulus, target // modulus)
        v += modulus * (((value-v*v)//modulus) * pow(2*v, -1, step) % step)
        modulus *= step
    assert modulus == target and (v*v-value) % target == 0
    return v


def setup(n, *, seed_limit=None, r=None):
    """Composite-input promise. Optional 3-power r and prefix length scale the controls."""
    if n < 4:
        raise ValueError('expected a composite integer')
    if n % 2 == 0:
        return Factor(2, 'even')
    if n % 3 == 0:
        return Factor(3, 'seed prime')
    if isqrt(n)**2 == n:
        return Factor(isqrt(n), 'square')
    if r is None:
        r = 1
        while (3*r)**16 <= n:
            r *= 3
        r = max(81, r)  # finite sizes only; leaves room below r/3 even if S=1
    else:
        q = r
        while q > 1 and q % 3 == 0:
            q //= 3
        if q != 1 or r < 81:
            raise ValueError('control radius must be a power of 3 of at least 81')
    target = isqrt(n.bit_length()) if seed_limit is None else seed_limit
    if target < 0:
        raise ValueError('negative seed count')
    S, primes = 1, []
    for p in count(5, 2):
        if len(primes) == target or 36*S*p > r:
            break
        if not is_prime(p):  # only candidate seed primes, never an auxiliary
            continue
        if n % p == 0:
            return Factor(p, 'seed prime')
        primes.append(p)
        S *= p
    mu = pow(n, -1, 3*S)
    if mu % 2 == 0:
        mu += 3*S
    g = gcd(mu, n)
    if 1 < g < n:
        return Factor(g, 'multiplier')
    # A guard for finite inputs (including the deliberately enlarged control r).
    if g == n or 4*mu >= 3*n:
        for v in range(5, isqrt(n)+1, 2):
            if n % v == 0:
                return Factor(v, 'finite trial division')
        raise ValueError('expected a composite integer')
    D = mu*n
    k0 = (r+4*S-1)//(4*S)
    k = (k0+(k0 % 3 == 0))*S
    assert r <= 4*k and 3*k <= r and gcd(k,r) == 1
    v = (hensel_one(D, 3, r*r) - r*pow(k, -1, r*r)) % (r*r)
    residue, Q = crt(0, 2, v, r*r), 2*r*r
    for p in primes:
        pp = p*p
        cm = hensel_one(D+p, p, pp)-2
        residue = crt(residue, Q, cm, pp)
        Q *= pp
    lower = isqrt(D)+Q+1
    m0 = lower+(residue-lower) % Q
    for j in count():
        v = 5+2*j
        if v*v > n:
            raise ValueError('expected a composite integer')
        if n % v == 0:
            return Factor(v, 'interleaved trial division')
        m = m0+j*Q
        a = m*m-D
        A, rem = divmod(a, r)
        assert not rem and gcd(A,r) == 1
        h = m+k*A
        b, rem = divmod(h*h-D,a)
        c = (m+2)**2-D
        assert not rem and (h+m) % r == 0 and b*r*r == (k*m+r)**2-k*k*D
        whole = False
        for v in (m, m+2, h, a, b, c):
            g = gcd(v,n)
            if 1 < g < n:
                return Factor(g, 'row gcd')
            whole |= g == n
        if whole or gcd(b,c) != 1:
            continue
        M = b*c
        z = h*(m+2)*pow(m,-1,n) % n
        assert z*z % n == M % n and 3*M*M > 4*D
        bases = tuple(crt(s % b,b,(m+2) % c,c) for s in (h,-h))
        flips = []
        for p in primes:
            assert c % (p*p) == p and b % p == 1
            co = M//p
            flips.append(co*((-2*(m+2)*pow(co,-1,p)) % p))
        return Row(n,D,r,k,m,a,h,b,c,tuple(primes),M,pow(z,-1,n),bases,tuple(flips),j)


def extract(n, probes):
    """Input (unit root, signed nonzero value) pairs; test the entire square kernel."""
    blocks = coprimes(abs(e) for _, e in probes)
    odd = [isqrt(b)**2 != b for b in blocks]
    rows = []
    for w, e in probes:
        assert e and gcd(w,n) == 1 and w*w % n == e % n
        row = int(e < 0) << len(blocks)
        for j, exponent in decompose(abs(e), blocks):
            if odd[j] and exponent % 2:
                row |= 1 << j
        rows.append(row)
    g = check_dependencies(rows, probes, n)
    return Factor(g, 'square relation') if g is not None else None, len(rows)-rank(rows)


def batch(row, masks):
    probes = [(row.m, row.a), (row.h*pow(row.m,-1,row.n) % row.n,row.b),
              (row.m+2,row.c)]
    for mask in masks:
        pair = row.query(mask)
        if isinstance(pair,Factor):
            return pair, None
        probes.append(pair)
    return extract(row.n,probes)


def controls():
    # These exits identify factors of N, not factors of the multiplier.
    for n,kw,expected in ((26,{},Factor(2,'even')), (49,{},Factor(7,'square')),
                          (39,{},Factor(3,'seed prime')),
                          (205,{'r':729,'seed_limit':1},Factor(5,'seed prime')),
                          (437,{'r':729,'seed_limit':1},Factor(23,'multiplier'))):
        assert setup(n,**kw) == expected and n % expected.value == 0
    # On 77 only all three nonsquare labels together can split; on 65 both
    # negative labels must enter together, and a repeated global sign is harmless.
    assert extract(77,[(13,15),(10,23),(31,345)]) == (Factor(11,'square relation'),1)
    assert extract(65,[(8,-1),(18,-1)]) == (Factor(13,'square relation'),1)
    assert extract(65,[(8,-1),(8,-1)]) == (None,1)
    assert extract(77,[(13,15),(10,23)]) == (None,0)
    # The row constructor receives only the products. No hidden primes are used
    # for generation, sign flips, lattice selection, or kernel extraction.
    for u,v in ((127,107),(521,607)):
        n = ((1 << u)-1)*((1 << v)-1)
        row = setup(n)
        assert isinstance(row,Row) and len(row.primes) >= 2
        top = (1 << len(row.primes))-1
        masks = list(dict.fromkeys([0,top,top//3,*(1 << i for i in range(len(row.primes)))]))
        X = row.k*(row.a+2*row.m)+row.r*(row.m+2)
        Y = row.r-2*row.k
        X1 = row.r*(row.m+2)+row.k*(row.m**2+2*row.m+row.D)
        Y1 = row.r+2*row.k*(row.m+1)
        assert X*X-row.D*Y*Y == X1*X1-row.D*Y1*Y1 == row.M*row.r**2
        assert X-row.h*Y == 2*row.r*row.b and X-(row.m+2)*Y == row.k*row.c
        assert X1+row.h*Y1 == 2*row.r*(row.m+1)*row.b and X1-(row.m+2)*Y1 == -row.k*row.c
        slopes = set()
        for mask in masks:
            root = row.slope(mask)
            slopes.add(root)
            assert (root*root-row.D) % row.M == 0
            assert (root+row.h) % row.b == 0
            assert all(root % p == (-(row.m+2) if mask >> i & 1 else row.m+2) % p
                       for i,p in enumerate(row.primes))
            P = 1
            for i,p in enumerate(row.primes):
                if mask >> i & 1:
                    P *= p
            assert (P*P*(X*X+row.D*Y*Y))**2 < row.M**2*row.D
            w, e = row.query(mask,crossed=False)
            s = isqrt(e)
            assert s*s == e and row.r*P % s == 0 and w in (s % n,-s % n)
            x,y = shortest(row.M,root,row.D)
            assert x*Y != y*X and x*Y1 != y*X1
        assert len(slopes) == len(masks)
        factor, nullity = batch(row,masks)
        assert factor is None or (1 < factor.value < n and n % factor.value == 0)
        print(f'{n.bit_length()} bits: r={row.r.bit_length()} bits, {len(row.primes)} selectable primes, '
              f'shift {row.shift}, {len(masks)} crossed words, kernel dim={nullity}, factor={factor}')
    print('Seed/multiplier/divisor exits, signed kernels, CRT words and exact nonhorizontal reductions passed.')


if __name__ == '__main__':
    print('Python',python_version())
    if len(sys.argv) == 1:
        controls()
    else:
        n = int(sys.argv[1]); limit = int(sys.argv[2]) if len(sys.argv) > 2 else n.bit_length()
        if limit < 1:
            raise ValueError('query count must be positive')
        row = setup(n)
        if isinstance(row,Factor):
            print(row)
        else:
            masks = range(min(limit,1 << len(row.primes)))
            f,dim = batch(row,masks)
            print(f'{len(row.primes)} seed primes; {len(masks)} words; kernel dimension {dim}; factor {f}')
