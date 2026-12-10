"""Blind paired shears, a dyadic TV certificate, and piecewise-quadratic Fourier sampling.

Run: python3 checks/non_weyl_quantum_sim.py
The 212-bit bound is computed by exact integer floor sums (not by sampling).
The small independent Fourier controls use mpmath; no factoring package is needed.
"""
from collections import Counter, defaultdict
from cmath import exp
from fractions import Fraction
from itertools import product
from math import ceil, gcd, lcm, sqrt, tau
from random import Random
from sys import version

import mpmath
from mpmath import mp


def common_orbit(xs, A):
    pivot = min((x for x in xs if x), key=lambda x: x & -x, default=0)
    if not pivot:
        return tuple(xs)
    low = pivot & -pivot
    inv = pow(pivot // low, -1, A // low)
    return tuple(x * inv % A for x in xs)


def blind_pair(N, g, x, A, B, H, T, rng):
    """Fixed-offset public sampler. Does not take the secret slope, order or factors."""
    m = B // H
    ys = tuple(pow(g, rng.randrange(A), N) * pow(x, rng.randrange(B), N) % N
               for _ in range(T))
    z = common_orbit([rng.randrange(A) for _ in range(T)], A)
    return ys, z, tuple(rng.randrange(m) for _ in range(T)), tuple(rng.randrange(m) for _ in range(T))


def random_offset_pair(N,g,x,A,B,H,T,parity,rng):
    """The changed experiment reports the independently selected first offset."""
    offset = 1-parity + 2*rng.randrange(A//2)
    return offset, blind_pair(N,g,x,A,B,H,T,rng)


def find_resonant_log(N,g,x,A,B,c,xs,f):
    """No order or slope input: test all dyadic low-frequency resonances."""
    D,M,L = A//2,A//B,2*f-2
    box = range(-L,L+1)
    for ks in product(box,repeat=len(xs)):
        for ls in product(box,repeat=len(xs)):
            aa = tuple(k+l for k,l in zip(ks,ls))
            if not any(aa):
                continue
            alpha = sum(a*z for a,z in zip(aa,xs))
            beta = -2*sum(l*z for l,z in zip(ls,xs))
            h = gcd(alpha,D)
            if beta%h:
                continue
            m0 = D//h
            r0 = ((beta//h)*pow(alpha//h,-1,m0)-c)%m0
            for d in range(r0,M,m0):
                if (d+c)%2 and pow(g,d,N) == x:
                    return d
    return None


def repaired_pair(N,g,x,A,B,H,T,parity,epsilon,rng):
    """All fixed slopes: expected polynomial time at fixed T and polynomial B/H.

    The extra TV above the original two-shear Born-to-ideal coupling is <= epsilon.
    """
    m,c = B//H,1-parity
    f = max(2,ceil(32*T*m/epsilon))
    ys = tuple(pow(g,rng.randrange(A),N)*pow(x,rng.randrange(B),N)%N for _ in range(T))
    xs = tuple(rng.randrange(A) for _ in range(T))
    u = 2*rng.randrange(A//2)+1
    if A <= 16*T*m/epsilon:
        d = next(v for v in range(A//B) if pow(g,v,N) == x)
    else:
        d = find_resonant_log(N,g,x,A,B,c,xs,f)
    v = tuple(rng.randrange(A) for _ in xs) if d is None else tuple((d+c)*u*z%A for z in xs)
    return (ys,common_orbit(xs,A),tuple(m*y//A for y in v),
            tuple(m*((y+2*u*z)%A)//A for y,z in zip(v,xs)))


def floor_sum(n, modulus, slope, intercept):
    """sum_{i=0}^{n-1} floor((slope*i+intercept)/modulus), including signed inputs."""
    total = 0
    while True:
        k, slope = divmod(slope, modulus)
        b, intercept = divmod(intercept, modulus)
        total += k * n * (n - 1) // 2 + b * n
        top = slope * n + intercept
        if top < modulus:
            return total
        n, intercept = divmod(top, modulus)
        slope, modulus = modulus, slope


def rectangle_count(modulus, ratio, a, b):
    """|u|<=a, |v|<=b, u + ratio*v = 0 mod modulus."""
    n = 2 * b + 1
    y = -ratio * b
    return floor_sum(n, modulus, ratio, a + y) - floor_sum(n, modulus, ratio, y - a - 1)


def frequency_layers(m, cutoff):
    bounds = [min(m, cutoff)]
    while bounds[-1] < cutoff:
        bounds.append(min(2 * bounds[-1], cutoff))
    k = len(bounds) - 1
    weights = [1 << (k-i-1) for i in range(k)] + [1]
    return list(zip(bounds, weights)), 1 << k


def shear_certificate(A, w, m, T, f):
    """Upper bounds for the *fixed slope's* ideal-record TV: (spectral, smoothing).

    This optional analysis accepts w. blind_pair never calls it. Each term is rational.
    """
    assert A >= 2 and A & (A-1) == 0 and w % 2 == 1 and A % m == 0 and f >= 2
    D = A // 2
    layers, unit = frequency_layers(m, 2*f-2)
    scale = unit * unit
    total = 0
    for j in range(D.bit_length()):
        modulus = 1 << j
        ratio = (w+2) * pow(w, -1, modulus) % modulus
        weighted = sum(wa * wb * rectangle_count(modulus, ratio, a, b)
                       for a, wa in layers for b, wb in layers)
        total += (modulus // 2 if j else 1) * (weighted**T - scale**T)
    spectral = Fraction(total, 2 * D * scale**T)
    noise = 2*T*m*(Fraction(1, 3*f) + Fraction(6, f**3) + Fraction(1, A))
    return spectral, noise


def exact_ideal_tv(A, w, m, T):
    hist = defaultdict(Counter)
    for xs in product(range(A), repeat=T):
        z = common_orbit(xs, A)
        tags = tuple((s*x % A)*m//A for s in (w, w+2) for x in xs)
        hist[z][tags] += 1
    cells = m**(2*T)
    s = 0
    for counts in hist.values():
        size = counts.total()
        s += (cells-len(counts))*size + sum(abs(c*cells-size) for c in counts.values())
    return Fraction(s, 2*A**T*cells)


def repair_checks():
    N,g,A,B = 65537,3,4096,64
    assert pow(g,32768,N) == N-1
    assert find_resonant_log(N,g,pow(g,3,N),A,B,0,(1,),4) == 3
    w,f = 41,2
    # Two coordinates, not separate one-shot calls. Exhaust the retained moments on no-hit rows.
    checked = 0
    for X in ((1,114),(99,278),(1,29),(167,205)):
        if find_resonant_log(N,g,pow(g,w,N),A,B,0,X,f) is not None:
            continue
        L,D = 2*f-2,A//2
        for a,b,c,e in product(range(-L,L+1),repeat=4):
            h = ((w*a+(w+2)*c)*X[0]+(w*b+(w+2)*e)*X[1])%A
            true = 1 if h == 0 else -1 if h == D else 0
            t = 2*(c*X[0]+e*X[1])%A
            baseline = (1 if t == 0 else -1 if t == D else 0) if (a+c,b+e) == (0,0) else 0
            assert true == baseline
            checked += 1
    assert checked >= 625
    # Public small-clock branch: exact ideal law, using only the verified logarithm in its short window.
    draw = repaired_pair(N,g,pow(g,3,N),64,8,2,2,1,0.1,Random(679))
    assert all(0 <= a < 4 for pair in draw[2:] for a in pair)
    off,_ = random_offset_pair(N,g,pow(g,41,N),A,B,4,2,1,Random(701))
    assert 0 <= off < A and off%2 == 0
    print(f'Congruence repair: found a resonant log; {checked} no-hit joint moments matched')


def small_shears():
    for modulus in (1, 2, 4, 8, 16, 32):
        for ratio, a, b in product(range(modulus), range(5), range(5)):
            direct = sum((i+ratio*j) % modulus == 0 for i in range(-a, a+1) for j in range(-b,b+1))
            assert rectangle_count(modulus, ratio, a, b) == direct
    # Test the exact annihilator identity separately from the loose union bound.
    A = 32
    for k in range(A):
        odd_average = sum(exp(1j*tau*k*u/A) for u in range(1,A,2))/(A//2)
        assert abs(odd_average - (1 if k == 0 else -1 if k == A//2 else 0)) < 2e-13
    for A,w,m,T in ((16,1,4,2), (32,7,2,2), (64,17,4,1)):
        tv = exact_ideal_tv(A,w,m,T)
        assert tv <= sum(shear_certificate(A,w,m,T,8))
        print(f'Ideal exact shared-orbit TV: A={A} w={w} m={m} T={T}: {tv}')
    # Positive-sign joint amplitudes from integer-power work fibers, with two lifts at some work labels.
    N,g,A,B,d,H = 85,3,16,4,3,2
    x = pow(g,d,N)
    rows = defaultdict(list)
    for a,b in product(range(A), range(B)):
        rows[pow(g,a,N)*pow(x,b,N)%N].append((a,b))
    actual = 0.0
    total = 0.0
    for fiber in rows.values():
        for j in range(A):
            rowmass = 0.0
            for k in range(B):
                amp = sum(exp(1j*tau*(a*j/A+b*k/B)) for a,b in fiber)/(A*B)
                p = abs(amp)**2
                tags = tuple(((k + off*B*j//A) % B)//H for off in (0,2))
                ideal = tuple((B//H)*(s*j%A)//A for s in (d,d+2))
                actual += p*(tags != ideal)
                rowmass += p
            assert abs(rowmass - len(fiber)/(A*A*B)) < 1e-13
            total += rowmass
    assert abs(total-1) < 1e-12 and 0 < actual < 1
    print(f'Wrapping Born control: two same-shot bins disagree with their ideal coupling with probability {actual:.6f}')


def fixture():
    # These two numbers certify the bound, not the draws in blind_pair.
    p, q = 6*3**64+1, 177*2**100+1
    for ell, power, z in ((3,3**64,p),(2,2**100,q)):
        assert (z-1)%power == 0 and power*power > z and pow(7,z-1,z) == 1
        assert gcd(pow(7,(z-1)//ell,z)-1,z) == 1
    N, w = p*q, (p+q-2)//2
    A, B, H = 1<<159, 1<<52, 1<<20
    m = B//H
    assert N.bit_length() == 212 and w%2 == 1 and 0 <= w < A//B
    assert lcm(2**100,3**64) >= A+B*w
    x = pow(7,(N-1)//2,N)
    assert pow(7,w,N) == x
    draw = blind_pair(N,7,x,A,B,H,2,Random(20261209))
    assert len(draw[0]) == 2 and all(0 <= v < m for pair in draw[2:] for v in pair)
    f = 4096*m
    spectral, noise = shear_certificate(A,w,m,2,f)
    per_shear = Fraction(124,H)  # 4+8*(1+ln H) < 124 as ln(2)<0.7.
    upper = spectral + noise + 4*per_shear
    lower = 1-Fraction(A//2,m**6)-6*per_shear
    assert upper < Fraction(84,100000) and lower > Fraction(999,1000)
    print(f'212-bit, T=2: spectral <= {float(spectral):.9f}, dither <= {float(noise):.9f}, Born TV < {float(upper):.9f}')
    print(f'212-bit, T=3: same blind proposal Born TV > {float(lower):.9f}')


def jacobi(a, n):
    sign = 1
    a %= n
    while a:
        while not a & 1:
            a //= 2
            if n%8 in (3,5):
                sign = -sign
        if a%4 == n%4 == 3:
            sign = -sign
        a, n = n%a, a
    return sign if n == 1 else 0


def phase(num, den):
    return mp.expjpi(2*mp.mpf(num%den)/den)


def restricted_coefficient(N, left, length, h):
    if h == 0:
        return mp.mpf(length)/N
    arg = mp.mpf(h)/N
    return (phase(-h*(2*left+length-1),2*N) * mp.sinpi(mp.mpf((h*length)%(2*N))/N)
            /(N*mp.sinpi(arg)))


def prepare_chirps(N, pieces, t, cutoff):
    """Each (left,length,a,b,c) piece represents ax^2+bx+c mod odd N."""
    L = min(cutoff,N//2)
    sources = []
    for left,length,a,b,c in pieces:
        a = t*a%N
        g = gcd(a,N)
        M = N//g
        factor = ((1j if M%4 == 3 else 1)*jacobi(a//g,M)/mp.sqrt(M))
        inv = pow(4*(a//g), -1, M)
        for h in range(-L,L+1):
            coef = phase(t*c,N)*restricted_coefficient(N,left,length,h)
            sources.append((coef*factor,g,M,inv,t*b+h))
    return sources


def amplitudes_at(sources,j):
    amp, denom = 0, mp.mpf(0)
    for weight,g,M,inv,b in sources:
        u = j+b
        if u%g == 0:
            amp += weight*phase(-inv*(u//g)**2,M)
            denom += mp.mpf(1)/M
    return amp, denom


def sample_piecewise_quadratic(N,pieces,epsilon,rng):
    """Approximate full positive-DFT (input frequency, work frequency). No factor data."""
    assert N%2 and 0 < epsilon < 1
    t = rng.randrange(N)
    L = ceil(32*len(pieces)**2/epsilon**2)
    precision = 100+8*(N.bit_length() + (len(pieces)*(2*L+1)).bit_length() + ceil(-mp.log(epsilon,2)))
    with mp.workprec(precision):
        sources = prepare_chirps(N,pieces,t,L)
        while True:
            _,g,M,_,b = rng.choice(sources)
            j = (-b+g*rng.randrange(M))%N
            amp, denom = amplitudes_at(sources,j)
            if rng.getrandbits(precision)*denom < (1<<precision)*abs(amp)**2:
                return j,t


def chirp_checks():
    with mp.workprec(105):
        N = 45
        pieces = [(39,10,5,2,7),(4,18,0,3,11),(22,17,4,-1,1)]
        cells = [[(s+i)%N for i in range(n)] for s,n,*_ in pieces]
        assert sorted(x for cell in cells for x in cell) == list(range(N))
        dephased_tv = 0
        for t in (0,1,3,5,15):
            sources = prepare_chirps(N,pieces,t,N//2)
            norm = 0
            for j in range(N):
                arms = [sum(exp(1j*tau*((t*(a*x*x+b*x+c)+j*x)%N)/N) for x in cell)/N
                        for (_,_,a,b,c),cell in zip(pieces,cells)]
                amp, _ = amplitudes_at(sources,j)
                assert abs(sum(arms)-amp) < 4e-14
                norm += abs(amp)**2
                if t == 1:
                    dephased_tv += abs(abs(amp)**2-sum(abs(v)**2 for v in arms))/2
            assert abs(norm-1) < mp.mpf('1e-28')
        assert dephased_tv > mp.mpf('0.1')
        # Independently test truncation on an odd length well beyond the retained frequency support.
        N = 401
        pieces = [(0,148,3,2,6),(148,253,5,-3,7)]
        cut = 9
        src = prepare_chirps(N,pieces,1,cut)
        sqerr = mp.mpf(0)
        for j in range(N):
            target = sum(exp(1j*tau*((a*x*x+(b+j)*x+c)%N)/N) for l,n,a,b,c in pieces for x in range(l,l+n))/N
            amp,_ = amplitudes_at(src,j)
            sqerr += abs(target-amp)**2
        assert 0 < sqerr < Fraction(len(pieces)**2,2*cut)
        sample = sample_piecewise_quadratic(45,[(0,23,5,2,7),(23,22,0,3,11)],0.2,Random(709))
        assert all(0 <= j < 45 for j in sample)
        print(f'Piecewise chirps: coherent-vs-dephased TV {float(dephased_tv):.6f}; truncated ket error {float(mp.sqrt(sqerr)):.6f}')


def mellin_checks():
    for p,gen in ((17,3),(41,6)):
        xs = [pow(gen,k,p) for k in range(p-1)]
        assert len(set(xs)) == p-1
        log = {x:k for k,x in enumerate(xs)}
        freq = 3
        coeff = [abs(sum(exp(1j*tau*((freq*log[x]-k*log[x+1])%(p-1))/(p-1))
                         for x in xs if x+1<p))/(p-1) for k in range(p-1)]
        assert max(abs(v - (1 if k in (0,freq) else sqrt(p))/(p-1)) for k,v in enumerate(coeff)) < 3e-14
        mass = sum(coeff)+1/sqrt(p-1)
        print(f'One additive translation in Mellin basis, p={p}: column mass {mass:.6f}')


def regev_check():
    N,D = 143,7
    xs = list(product(range(D),repeat=2))
    F = {(i,j):pow(4,i,N)*pow(9,j,N)%N for i,j in xs}
    w = (1,2,4,7,4,2,1)
    P = {(i,j):Fraction(w[i]*w[j],sum(w)**2) for i,j in xs}
    work = Counter()
    for z in xs:
        work[F[z]] += P[z]
    mu = max(work.values())
    pairs = sum(P[z]*P[v] for z in xs for v in xs if gcd(F[z]-F[v],N) == 1)
    maxedge = 0
    for i,j in xs:
        trace = Counter()
        for a,b in xs:
            u = ((a+i)%D,(b+j)%D)
            diff = (F[u]-F[a,b])%N
            if gcd(diff,N) == 1:
                trace[diff] += sqrt(P[a,b]*P[u])
        maxedge = max(maxedge,max(trace.values(),default=0))
    assert 0 < maxedge <= 4*mu and pairs > Fraction(1,2)
    units = [i for i in range(35) if gcd(i,35) == 1]
    for h in ((0,1),(2,2),(-2,3),(3,6)):
        hit = sum(pow(a,2*h[0],35)*pow(b,2*h[1],35)%35 == 1 for a,b in product(units,repeat=2))
        assert hit == gcd(4,2*h[0],2*h[1])*gcd(6,2*h[0],2*h[1])*len(units)
    print(f'Multiclock witness: unit-edge mass {float(pairs):.6f}, largest tested overlap {maxedge:.6f} <= {float(4*mu):.6f}')


def recover_from_alias_counts(N,g,estimate):
    """A decoder, NOT a blind estimator: estimate(Q) may be arbitrary when Q<=r."""
    candidates = []
    for j in range(N.bit_length()):
        s = 1<<j
        lo,hi = 2*s+1,4*s+1
        while lo < hi:
            mid = (lo+hi)//2
            if 5*estimate(mid) >= 12:
                hi = mid
            else:
                lo = mid+1
        d = (lo-1)//2
        if d and pow(g,d,N) == 1:
            candidates.append(d)
    return min(candidates,default=None)


def alias_checks():
    calls = 0
    for N in (15,21,33,35,77):
        for g in range(1,N):
            if gcd(g,N) != 1:
                continue
            r = next(t for t in range(1,N+1) if pow(g,t,N) == 1)
            def noisy(Q):
                nonlocal calls
                calls += 1
                if Q <= r:
                    return 1234567
                count = (Q-1)//r + 1
                return Fraction((119 if count == 2 else 81)*count,100)
            assert recover_from_alias_counts(N,g,noisy) == r
    print(f'Near-alias count decoder: {calls} calls including adversarial off-promise answers')


if __name__ == '__main__':
    print(f'CPython {version.split()[0]}; mpmath {mpmath.__version__}')
    small_shears()
    repair_checks()
    fixture()
    chirp_checks()
    mellin_checks()
    regev_check()
    alias_checks()
