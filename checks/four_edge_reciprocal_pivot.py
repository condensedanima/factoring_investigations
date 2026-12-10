"""Exact finite norm-cycle and auxiliary-only Legendre pivots; standard library."""
from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt, prod
from random import Random


@cache
def factors(n):
    f = Counter()
    p = 2
    while p*p <= n:
        while n % p == 0:
            f[p] += 1
            n //= p
        p = 3 if p == 2 else p+2
    if n > 1:
        f[n] += 1
    return f


def split_square(f, sign):
    return (sign * prod(p for p,e in f.items() if e % 2),
            prod(p**(e//2) for p,e in f.items()))


def roots(parts):
    rs, m = [0], 1
    for ell, u in parts:
        choices = {u % ell, -u % ell}
        rs = [r + m*((v-r)*pow(m,-1,ell) % ell) for r in rs for v in choices]
        m *= ell
    return sorted(r for r in rs if 2*r <= m)  # global conjugation


@cache
def local_root(n,p):  # finite trial at known auxiliary primes only
    if p == 2:
        return 1
    if p % 4 == 3:
        u = pow(n,(p+1)//4,p)
    else:
        u = next(k for k in range(1,p//2+1) if (k*k-n) % p == 0)
    assert (u*u-n) % p == 0
    return u


def shortest(n,d,r):
    """Exhaust the Hermite ellipse, including ties; independent of basis reduction."""
    m = abs(d)
    best, vectors = m*m, [(m,0)]
    for y in range(1, isqrt(2*m*(isqrt(n)+1)//n)+1):
        x = (r*y + m//2) % m - m//2
        h = x*x+n*y*y
        if h < best:
            vectors, best = [], h
        if h == best:
            vectors.append((x,y))
            if 2*x == -m:
                vectors.append((-x,y))
    assert 3*best*best <= 4*m*m*n
    return vectors


def mul(n,s,t):
    x,y = s; u,v = t
    return x*u+n*y*v, x*v+y*u


def cycle(n,p,q,m,a,mp,branches):
    (b1,h1),(b2,h2) = branches
    c = mp*mp-n
    seed = mul(n,(mp,1),(m,-1))
    x2,y2 = mul(n,(h2,1),seed)
    assert x2*x2-n*y2*y2 == b2*c*a*a
    for U,V in ((1,1),(3,2),(0,1),(p,1),(q,1),(n,1)):
        X,Y = mul(n,mul(n,(h1,1),seed),(U*U+n*V*V,2*U*V))
        Z = a*(U*U-n*V*V)
        g = gcd(X,Y,Z); X,Y,Z = X//g, Y//g, Z//g
        assert X*X-n*Y*Y == b1*c*Z*Z and gcd(Z,n) == 1
        ratio = h2*X*a*pow(h1*x2*Z,-1,n) % n
        assert gcd(ratio+1,n) == gcd(U,n)


class DirectGCD(Exception):
    pass


def unit(x,n):
    g = gcd(x,n)
    if 1 < g < n:
        raise DirectGCD(g)
    assert g == 1
    return x


def pivots(n,b,c,*,hybrid_cost=None):
    """No root of b*c modulo n, nor either input prime, is passed to this search."""
    fac = factors(abs(b)) + factors(c)
    d,t = split_square(fac, 1 if b>0 else -1)
    support = {d: tuple(p for p,e in fac.items() if e%2)}
    start = (d,t % n); seen = {start}; todo = [(d,t % n,0)]; expanded = set()
    while todo:
        d,w,stage = todo.pop()
        if abs(d) == 1 or (d,w) in expanded: continue
        expanded.add((d,w))
        for r in roots((p,local_root(n,p)) for p in support[d]):
            choices = set(shortest(n,d,r))
            if d*d < n: assert all(y==0 for _,y in choices)
            if hybrid_cost is not None: choices.add((r,1))
            for x,y in choices:
                if y == 0: continue
                e,rem = divmod(x*x-n*y*y,d)
                assert rem == 0
                if hybrid_cost is None:
                    assert 3*e*e <= 4*n
                    if stage: assert y == 1 and e*e < n
                else:
                    hybrid_cost[0] += 1
                if gcd(e,n) == n: continue
                unit(e,n)
                z = isqrt(abs(e))
                if z*z == abs(e):
                    h = 1 if e>0 else -1
                else:
                    if hybrid_cost is not None: hybrid_cost[1] = max(hybrid_cost[1],abs(e))
                    fac = factors(abs(e))
                    h,z = split_square(fac, 1 if e>0 else -1)
                    support[h] = tuple(p for p,j in fac.items() if j%2)
                v = w*x*pow(unit(h*z,n),-1,n) % n
                assert (v*v*h-b*c) % n == 0
                v = min(v,n-v); seen.add((h,v))
                if (hybrid_cost is None and stage==0) or (hybrid_cost is not None and abs(h)<abs(d)):
                    todo.append((h,v,stage+1))
    return seen


def run():
    rng = Random(20261207)
    primes = [i for i in range(2000,4000) if all(i%j for j in range(2,isqrt(i)+1))]
    stats = Counter(); witnesses = {}
    for _ in range(24):
        p,q = rng.sample(primes,2); n = p*q
        m = isqrt(n)+2; m += m%2; mp = m+2
        a,c = m*m-n, mp*mp-n
        rows = sorted((((h*h-n)//a,h) for h in roots((p**e,m) for p,e in factors(a).items())),
                      key=lambda row:(abs(row[0])==1,abs(row[0])))
        assert gcd(prod(b for b,_ in rows)*a*c,n) == 1
        if len(rows) >= 2:
            stats['two branches'] += 1
            cycle(n,p,q,m,a,mp,rows[:2]); stats['norm cycle checks'] += 6
        try:
            ends = [pivots(n,b,c) for b,_ in rows]
        except DirectGCD as exc:
            assert n % exc.args[0] == 0
            stats['early pivot gcd'] += 1; continue
        # Only now use the original rows' known roots to grade the completed search.
        signs = defaultdict(list); flags = set()
        for j,((b,h),end) in enumerate(zip(rows,ends)):
            base = h*mp*pow(m,-1,n) % n
            for k,v in sorted(end):
                t = v*pow(base,-1,n) % n
                if k == 1:
                    flags.add('square base')
                    if 1 < (g := gcd(t-1,n)) < n:
                        flags.add('square split')
                        if abs(b) > 1:
                            witnesses.setdefault('nontrivial square split',(n,b,c,v,g))
                for i,u in signs[k]:
                    if i != j: flags.add('cross match')
                    if 1 < (g := gcd(t-u,n)) < n:
                        kind = 'cross split' if i != j else 'within split'
                        flags.add(kind)
                        witnesses.setdefault(kind,(n,rows[i],rows[j],k,g))
                signs[k].append((j,t))
        useful = any('split' in flag for flag in flags)
        stats['useful'] += useful
        for flag in flags: stats[flag] += 1
        if n == 11706151:
            cost = [0,0]; common = {1:1}
            assert {b for b,h in rows} == {-475,1,266,3269}
            # Also grant free factorization of EVERY scalar quotient. Expand every
            # strictly decreasing kernel; retain all leaves for pair comparisons.
            hybrid = [pivots(n,b,c,hybrid_cost=cost) for b,_ in rows]
            for (_,h),end in zip(rows,hybrid):
                base = h*mp*pow(m,-1,n) % n
                for k,v in end:
                    t = v*pow(base,-1,n) % n
                    old = common.setdefault(k,t)
                    assert t == old or (t+old)%n == 0
            print('full monotone hybrid negative:',n,'pivots, largest factored quotient',cost)
        if n == 6971179:
            assert len(rows) == 4 and 'square base' in flags and not useful
        if n == 9883801:
            assert (8,3161) in rows and c == 26103 and 'square split' in flags
            assert (11849,1) in shortest(n,52206,11849)
            assert 11849**2-n == 52206*50**2
            assert gcd(2*11849*pow(50,-1,n)-3161*mp*pow(m,-1,n),n) == 2969
    print(dict(sorted(stats.items())))
    for key,value in sorted(witnesses.items()): print(key,value)


if __name__ == '__main__':
    run()
