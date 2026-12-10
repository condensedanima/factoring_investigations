#!/usr/bin/env python3
"""Exact finite-field checks for the orbit-subresultant log. Python stdlib only.
Run: python3 checks/subresultant_orbit_doubling.py (expected output in the log).
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, isqrt
from platform import python_version

SMALL = 65537
FIELD = (1 << 61) - 1


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def product(xs, p):
    v = 1
    for x in xs:
        v = v * x % p
    return v


def omit(xs, p):
    # All products with one position omitted, including inputs with zeros.
    left = []
    v = 1
    for x in xs:
        left.append(v)
        v = v * x % p
    v = 1
    for i in range(len(xs) - 1, -1, -1):
        left[i] = left[i] * v % p
        v = v * xs[i] % p
    return left


def ratio(num, den, p):
    return num * pow(den, -1, p) % p if den % p else ('inf' if num % p else '00')


def root(s, p):
    return ratio(-s[1], s[0], p)


def monic(xs, p):
    f = [1]  # Ascending powers.
    for x in xs:
        f = [((f[j - 1] if j else 0) - x * (f[j] if j < len(f) else 0)) % p
             for j in range(len(f) + 1)]
    return f


def rank(matrix, p, determinant=False):
    a = [row[:] for row in matrix]
    h = len(a)
    w = len(a[0]) if h else 0
    if determinant:
        assert h == w
    r, det = 0, 1
    for j in range(w):
        i = next((i for i in range(r, h) if a[i][j] % p), None)
        if i is None:
            continue
        if i != r:
            a[i], a[r] = a[r], a[i]
            det = -det
        pivot = a[r][j] % p
        det = det * pivot % p
        inv = pow(pivot, -1, p)
        for i in range(r + 1, h):
            v = a[i][j] * inv % p
            if v:
                for k in range(j + 1, w):
                    a[i][k] = (a[i][k] - v * a[r][k]) % p
        r += 1
        if r == h:
            break
    return (det if r == h else 0) if determinant else r


def sylvester(P, Q, p, k):
    m, s = len(P) - 1, len(Q) - 1
    assert k in (0, 1) and k <= min(m, s) and (k, m, s) != (1, 1, 1)
    top = m + s - k - 1
    rows = [[f[i-shift] if 0 <= i-shift < len(f) else 0 for i in range(top, -1, -1)]
            for f, copies in ((P, s-k), (Q, m-k)) for shift in range(copies-1, -1, -1)]
    if not k:
        return rank(rows, p, True)
    return (rank([row[:-1] for row in rows], p, True),
            rank([row[:-2] + row[-1:] for row in rows], p, True))


def bezout_entries(P, Q, p):
    m = len(P)-1
    q = Q[:]
    while len(q)>m:
        z = q.pop()
        offset = len(q)-m
        for j in range(m):
            q[offset+j] = (q[offset+j]-z*P[j])%p
    q += [0]*(m+1-len(q))
    B = [[0]*m for _ in range(m)]
    for i in range(1,m+1):
        for j in range(i):
            v = P[i]*q[j]-P[j]*q[i]
            for k in range(i-j):
                B[i-1-k][j+k] = (B[i-1-k][j+k]+v)%p
    return (rank([row[1:] for row in B[1:]],p,True),
            -rank([row[:1]+row[2:] for row in B[1:]],p,True)%p)


def sres(A, qa, p):
    t = [x * pow(product((v-a for v in A if v != a), p), -1, p) % p
         for a, x in zip(A, omit(qa, p))]
    return sum(t) % p, -sum(a*x for a, x in zip(A, t)) % p


def data(N, A, B, p):
    qa = [product((a*b - N for b in B), p) for a in A]
    t = omit(qa, p)
    R, U, V = product(qa, p), sum(t) % p, sum(a*x for a,x in zip(A,t)) % p
    return R, sres(A, qa, p), U, V


def rect(N, A, B, p):
    R, U, V = 1, 0, 0
    for a in A:
        for b in B:
            w = a*b-N
            R, U, V = R*w%p, (U*w+R)%p, (V*w+a*R)%p
    return R, U, V


def merge(t, u, p):
    r,x,y = t
    s,z,w = u
    return r*s%p, (r*z+s*x)%p, (r*w+s*y)%p


def band(N, r, u):
    return list(range(2 + (u-2) % r, isqrt(N)+1, r))


def complete_checks():
    print('N r:u D m s hits Rzero Sroot Jroot')
    for N,r,u in [(53*59,3,2), (101*103,5,1), (10007,5,1), (105,3,1),
                  (1155,11,4), (1155,3,0), (121,3,2)]:
        A = band(N,r,u)
        B = range((N + A[-1]-1)//A[-1], N//A[0]+1)
        p = 1000000007
        assert p > max(N,A[-1]*B[-1])
        divs = [a for a in range(2,isqrt(N)+1) if N%a==0]
        hits = [a for a in A if N%a==0]
        R,S,U,V = data(N,A,B,p)
        rc,uc,vc = rect(N,A,B,p)
        assert R == rc and (R==0) == bool(hits)
        if len(hits)==1:
            assert root(S,p) == ratio(V,U,p) == ratio(vc,uc,p) == hits[0]
            a = hits[0]
            assert S[0]*product((x-a for x in A if x!=a),p)%p == U
        elif len(hits)>1:
            assert S==(0,0) and (U,V,uc,vc)==(0,0,0,0)
        print(N, f'{r}:{u}', len(divs), len(A), len(B), hits, int(R==0), root(S,p), ratio(V,U,p))
    assert prime(10007)
    print('hash N D R primes min-singletons mean-success-ppm (C=4)')
    for N in (53*59,101*103,105,1155,121):
        vals = [a for a in range(2,isqrt(N)+1) if N%a==0]
        D = len(vals)
        R = 4 * (N-1).bit_length() * (1 << (D-1).bit_length())
        ps = [r for r in range(R,2*R+1) if prime(r)]
        singles = [sum(k==1 for k in Counter(a%r for a in vals).values()) for r in ps]
        prob = sum(Fraction(t,r) for t,r in zip(singles,ps)) / len(ps)
        print(N,D,R,len(ps),min(singles),int(10**6*prob))


def literal_checks():
    p = SMALL
    count, bezout_count = 0, 0
    for N, A, B in [(3127,[50,51,52,53,54],[57,58,59,60,61]),
                    (10403,[97,98,99,100,101],[101,102,103,104]),
                    (10007,[93,94,95,96],[102,103,104,105,106]),
                    (105,[3,5,7],[13,14,15,16,17]), (1155,[3,7,11,15],[77,105,133,161,189]),
                    (121,[5,8,11],[9,10,11,12]), (765,[20,22,24,26],[34,45])]:
        # Include both one-sided degree-one endpoint conventions and singular minors.
        for m in range(1,len(A)+1):
            for s in range(1,len(B)+1):
                if m==s==1:
                    continue
                a,b = A[:m],B[:s]
                P,Q = monic(a,p),monic([N*pow(x,-1,p)%p for x in b],p)
                Q = [v*product(b,p)%p for v in Q]
                R,S,U,V = data(N,a,b,p)
                assert (sylvester(P,Q,p,0),sylvester(P,Q,p,1)) == (R,S)
                if m>=2:
                    sign = (-1)**(m*(m-1)//2+m-1)
                    assert bezout_entries(P,Q,p) == (sign*S[0]%p,-sign*S[1]%p)
                    bezout_count += 1
                # Packed univariate resultant, and ordinary shifted resultant to order 2.
                h = [1,0,0,0]
                z = [1,0,0]
                dz_dilate = 0
                r0 = 1
                nonzero = []
                hit = []
                for x in a:
                    qx = product((x*t-N for t in b),p)
                    h = [h[0]*qx%p,h[1]*qx%p,(h[2]*qx+h[0])%p,(h[3]*qx+h[1]+x*h[0])%p]
                    for t in b:
                        v = x*t-N
                        z = [v*z[0]%p,(v*z[1]+t*z[0])%p,(v*z[2]+t*z[1])%p]
                        r0,dz_dilate = r0*v%p,(dz_dilate*v+x*t*r0)%p
                        if v%p:
                            nonzero.append((t,v))
                        else:
                            hit.append((x,t))
                assert h == [R,0,U,V] and z[0] == r0 == R
                if len(hit)==1:
                    x,t = hit[0]
                    assert z[1]==t*product((v for _,v in nonzero),p)%p
                    assert z[2]==z[1]*sum(j*pow(v,-1,p) for j,v in nonzero)%p
                    assert ratio(dz_dilate,z[1],p)==x
                count += 1
        split_a, split_b = len(A)//2, len(B)//2
        allrect = rect(N,A,B,p)
        assert allrect == merge(rect(N,A[:split_a],B,p),rect(N,A[split_a:],B,p),p)
        assert allrect == merge(rect(N,A,B[:split_b],p),rect(N,A,B[split_b:],p),p)
        def additive(a):
            R,_,U,V = data(N,a,B,p)
            return R,U,V
        assert additive(A)==merge(additive(A[:split_a]),additive(A[split_a:]),p)
        hit = [(a,b) for a in A for b in B if a*b==N]
        if len(hit)==1:
            x,t = hit[0]
            A1,A2 = (A[:split_a],A[split_a:]) if x in A[:split_a] else (A[split_a:],A[:split_a])
            B1,B2 = (B[:split_b],B[split_b:]) if t in B[:split_b] else (B[split_b:],B[:split_b])
            S = data(N,A,B,p)[1]
            ra = product((product((a*b-N for b in B),p)*pow((a-x)%p,-1,p) for a in A2),p)
            rb = product((a*b-N for a in A if a!=x for b in B2),p)
            assert S == tuple(ra*c%p for c in data(N,A1,B,p)[1])
            assert S == tuple(rb*c%p for c in data(N,A,B1,p)[1])
    R1,S1,_,_ = data(765,[20,22],[34,45],p)
    R2,S2,_,_ = data(765,[24,26],[34,45],p)
    _,S,_,_ = data(765,[20,22,24,26],[34,45],p)
    assert R1*R2%p and root(S1,p)==root(S2,p)==23 and (23*S[0]+S[1])%p!=0
    print('direct Sylvester/jet comparisons',count)
    print('direct Bezout adjugate comparisons',bezout_count)
    print('split counterexample mod',p,'R1,S1,R2,S2,S,S(23):',R1,S1,R2,S2,S,(23*S[0]+S[1])%p)
    # Two honest hashed buckets for the same N with identical entire translation resultants.
    N,p = 1110,40559
    assert prime(p)
    pure = []
    for u,B in ((2,[222,555]),(3,[185,370])):
        A = band(N,5,u)
        assert [a for a in A if N%a==0]==[u] and N//u in B and A[-1]*B[-1]<p
        zeros = [N*pow(b,-1,p)-a for a in A for b in B]
        scale = pow(product(B,p),len(A),p)
        pure.append([v*scale%p for v in monic(zeros,p)])
    assert pure[0]==pure[1] and pure[0][1]
    print('identical shift polynomials N=1110 ell=40559 roots=2,3 degree and first coefficients:',
          len(pure[0])-1,pure[0][:3])


def prefixes(N, start, step, B, wanted, p):
    # Complementary root formula computes the actual scaled minors, even at hits.
    y = [N*pow(b,-1,p)%p for b in B]
    beta = product(B,p)
    d = [pow(product((v-u for u in y if u!=v),p),-1,p) for v in y]
    py = [1]*len(B)
    R,U,V = 1,0,0
    out = {}
    for m in range(1,max(wanted)+1):
        a = start+(m-1)*step
        q = product((a*b-N for b in B),p)
        R,U,V = R*q%p,(U*q+R)%p,(V*q+a*R)%p
        py = [w*(z-a)%p for w,z in zip(py,y)]
        if m not in wanted:
            continue
        v = [x*w%p for x,w in zip(d,omit(py,p))]
        scale = (-1 if m*(len(B)-1)%2 else 1)*pow(beta,m-1,p)
        c1,c0 = sum(v)*scale%p,-sum(x*z for x,z in zip(v,y))*scale%p
        out[m] = (c1,c0,U,V,root((c1,c0),p),ratio(V,U,p))
    return out


def hankel(seq, h, p):
    return rank([seq[i:i+h] for i in range(h)],p)


def shift_rank(seq, points, order, degree, p):
    return rank([[pow(points[k],d,p)*seq[k+j]%p for j in range(order+1) for d in range(degree+1)]
                 for k in range(len(seq)-order)],p)


def prefix_checks():
    for N,A,B,kmax in [(3127,24,list(range(57,62)),5),(10403,38,list(range(99,108)),6),
                        (10007,36,list(range(99,108)),6)]:
        lengths = [2**k for k in range(kmax+1)]
        result = prefixes(N,A,1,B,set(lengths),SMALL)
        for m in lengths:
            _,S,U,V = data(N,range(A,A+m),B,SMALL)
            assert result[m]==(*S,U,V,root(S,SMALL),ratio(V,U,SMALL))
        print('dyadic N=',N,'L=',lengths,sep='')
        print('  (c1,c0,rho,eta)',[(result[m][0],result[m][1],*result[m][4:]) for m in lengths])
    q = 65539
    assert prime(q) and prime(65537) and prime(4294967291)
    lengths = [2**k for k in range(15)]
    linear = list(range(1,97))
    wanted = set(linear+lengths)
    print('ranks in field 2^61-1, columns=c1,c0,D1,DT,rho,eta')
    for N in (65537*q,4294967291):
        out = prefixes(N,2,1,list(range(q-6,q+7)),wanted,FIELD)
        assert not any(N%a==0 for a in range(2,2+lengths[-1]))
        print('  N',N)
        def report(label,ns,fn):
            seqs = [[out[m][j] for m in ns] for j in range(6)]
            assert all(isinstance(x,int) for seq in seqs for x in seq)
            print('   ',label,[fn(seq) for seq in seqs])
        report('L Hankel24',linear,lambda s:hankel(s,24,FIELD))
        report('L shifts o3 d3',linear,lambda s:shift_rank(s,linear,3,3,FIELD))
        report('2^k Hankel7',lengths,lambda s:hankel(s,7,FIELD))
        report('2^k shifts o3 d2 in k',lengths,lambda s:shift_rank(s,list(range(15)),3,2,FIELD))
        report('2^k shifts o3 d2 in L',lengths,lambda s:shift_rank(s,lengths,3,2,FIELD))


def laurent(num,den,n,p):
    # Return the z^-1 through z^-n coefficients at infinity, incl. finite tails.
    d = len(den)-1
    inv = pow(den[-1],-1,p)
    out = []
    for k in range(n+1):
        val = num[d-k] if 0<=d-k<len(num) else 0
        val -= sum(den[d-j]*out[k-j] for j in range(1,min(d,k)+1))
        out.append(val*inv%p)
    return out[1:]


def degree_checks():
    p = SMALL
    print('length m: Laurent-Hankel ranks (two-cofactor relative product, one-cofactor additive jet)')
    for m in (2,4,8,16,32):
        A = range(2,2+m)
        f = monic(A,p)
        b,c = 83,89
        fb = [v*pow(b,-i,p)%p for i,v in enumerate(f)]
        fc = [v*pow(c,-i,p)%p for i,v in enumerate(f)]
        jp = [i*f[i]%p for i in range(1,len(f))]
        jn = [(i-m)*f[i]%p for i in range(m)]
        ranks = (hankel(laurent(fb,fc,2*m-1,p),m,p),
                 hankel(laurent(jn,jp,2*m-3,p),m-1,p))
        assert ranks==(m,m-1)
        print(m,ranks)
    section_ranks = []
    for m in (2,4,8,16,32):
        f = monic(range(2,2+m),FIELD)
        fb = [v*pow(83,-i,FIELD)%FIELD for i,v in enumerate(f)]
        fc = [v*pow(89,-i,FIELD)%FIELD for i,v in enumerate(f)]
        step = 1 << (m-1).bit_length()
        series = laurent(fb,fc,step*(m-1)+m,FIELD)
        dimension = rank([[series[k*step+r] for k in range(m)] for r in range(m)],FIELD)
        assert dimension == m
        section_ranks.append(dimension)
    print('binary Cartier-section ranks m=2,4,8,16,32:',section_ranks)
    # Full s x s seam ranks on integer APs, not arbitrary coefficient vectors.
    print('s: seam ranks (c1,c0,rho,eta)')
    for s in (2,4,8,16):
        B = range(104,104+s)
        rows = [[data(10403,range(64-h,64+t),B,p) for t in range(1,s+1)] for h in range(1,s+1)]
        ranks = [rank([[f(entry) for entry in row] for row in rows],p) for f in
                 (lambda v:v[1][0],lambda v:v[1][1],lambda v:root(v[1],p),lambda v:ratio(v[3],v[2],p))]
        assert ranks[:2]==[s,s]
        print(s,ranks)
    # Every target below has a unique divisor in the specified shifted subblock A.
    m,r = 24,3
    A = [97+i*r for i in range(m)]
    b,c = 409,419
    assert prime(b) and prime(c)
    assert all([x for x in A if a*t%x==0]==[a] for a in A for t in (b,c))
    assert A[-1]**2 <= A[0]*b
    # Interpolation matrix for projective pairs (U,V) of max degree d.
    def interpolation_rank(aset,bset,d):
        return rank([[*(pow(a*t,i,FIELD) for i in range(d+1)),
                      *((-a*pow(a*t,i,FIELD))%FIELD for i in range(d+1))]
                     for a in aset for t in bset],FIELD)
    two = [interpolation_rank(A,(b,c),d) for d in (22,23,24)]
    assert two==[46,48,48]
    print('promise interpolation m=24 ranks at d=22,23,24:',two)
    # Sixty-four balanced, globally singleton semiprimes in two fixed intervals.
    aa = []
    for x in range(1009,1401):
        if prime(x) and (not aa or x-aa[-1]>=40):
            aa.append(x)
            if len(aa)==8:
                break
    bb = [x for x in range(4001,4100) if prime(x)][:8]
    assert len(aa)==len(bb)==8 and all(x*bb[-1]<y*bb[0] for x,y in zip(aa,aa[1:]))
    assert 1400**2 < aa[0]*bb[0]
    grid = [interpolation_rank(aa,bb,d) for d in (30,31,32)]
    print('separated RSA grid',aa,bb,'ranks at d=30,31,32:',grid)
    tight = list(range(1009,1024,2))
    assert all([x for x in tight if a*t%x==0]==[a] for a in tight for t in bb)
    print('tight AP x cofactor primes ranks at d=27,31,32:',
          [interpolation_rank(tight,bb,d) for d in (27,31,32)])
    # Reconstruct a factorial by central binomials from the projective answer, no hidden root.
    seen = []
    def fact(n):
        if n<2:
            return 1
        k = n//2
        A = list(range(2,2*k+1,2))
        y,z = 2*(k+1),2*(2*k+1)
        N = y*z
        assert p>N and A[-1]**2<=N
        _,S,_,_ = data(N,A,[y,z],p)
        val = ratio(S[0]*z+S[1],S[0]*y+S[1],p)
        assert val==comb(2*k,k)%p
        seen.append((k,val))
        return val*fact(k)**2*(n if n%2 else 1)%p
    answer = fact(93)
    assert answer==factorial(93)%p
    print('93! mod 65537 via projective minors',answer,'(k,C(2k,k))',seen)


def boundary_checks():
    N = 1009*1013
    A = band(N,3,1)
    assert prime(1009) and prime(1013) and [x for x in A if N%x==0]==[1009]
    lo,hi = (N+A[-1]-1)//A[-1], N//A[0]
    ranks = []
    for k in range(2,9):
        m = 2**k
        xs = sorted({a%m for a in A if a%2})
        ys = sorted({b%m for b in range(lo,min(lo+m,hi+1)) if b%2})
        t = rank([[int((x*y-N)%m==0) for y in ys] for x in xs],SMALL)
        assert t == 1 << (k-1)
        ranks.append(t)
    print('low-bit interface singleton N=',N,' k=2..8 ranks=',ranks,sep='')


if __name__ == '__main__':
    print('Python',python_version())
    complete_checks()
    literal_checks()
    prefix_checks()
    degree_checks()
    boundary_checks()
    print('all exact checks passed')
