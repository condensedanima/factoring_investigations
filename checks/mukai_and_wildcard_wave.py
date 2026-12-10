"""Exact finite controls for CRT-routed diagonal cubics and a theta commutator.
Run: python3 checks/mukai_and_wildcard_wave.py (standard library only).
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import gcd, lcm, prod


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def polar(c, a, b, d):
    return sum(v * x * y * z for v, x, y, z in zip(c, a, b, d, strict=True))


def binary(c, r, s):
    """Four rows with prescribed *normalized* U²V and UV² coefficients."""
    signs = (1, -1, 1, -1)
    ell = tuple(F(1, a) for a in c)
    x = tuple(t * a for t, a in zip(signs, ell))
    A, B = ell[0] + ell[1], ell[2] + ell[3]
    u = (B, B, -A, -A)
    b = tuple(t * v for t, v in zip(signs, u))
    det = ell[0] * b[1] - ell[1] * b[0]
    z = ((r * b[1] - ell[1]) / det, (ell[0] - r * b[0]) / det, 0, 0)
    q = dot(signs, [v * v for v in z])
    y = tuple(v + (s - q) * w / 2 for v, w in zip(z, u))
    assert polar(c, x, x, y) == r and polar(c, x, y, y) == s
    return x, y


def denominator(c):
    # y is rational polynomial of degree <=2 in r and affine in s.
    # Differences at ±1 recover its rational coefficients exactly.
    x, y0 = binary(c, 0, 0)
    a, b, d = (binary(c, *w)[1] for w in ((1, 0), (-1, 0), (0, 1)))
    out = list(x) + list(y0)
    for p, m, one, z in zip(a, b, d, y0):
        out.extend(((p - m) / 2, (p + m) / 2 - z, one - z))
    return lcm(*(v.denominator for v in out))


def crt(m, a, n, b):
    return a + m * ((b - a) * pow(m, -1, n) % n)


def basis(values):
    # Independent coprime containers; the containers need not be primes.
    B = set(v for v in values if v > 1)
    while True:
        split = next(((a, b, g) for a in B for b in B if a < b and (g := gcd(a,b)) > 1), None)
        if split is None:
            return sorted(B)
        a,b,g = split
        B.difference_update((a,b)); B.update(v for v in (a//g,b//g,g) if v>1)


def exponent(v, b):
    k = 0
    while v % b == 0:
        v //= b; k += 1
    return k


def normalize(c, m):
    B = basis(c)
    scale = F(1)
    changes = [F(1) for _ in c]
    new = [1] * len(c)
    for b in B:
        e = [exponent(v, b) for v in c]
        h = max(range(3), key=lambda j: sum(x % 3 == j for x in e[:m]))
        scale /= b**h
        for i,k in enumerate(e):
            rem = (k-h)%3
            changes[i] *= F(b)**((rem+h-k)//3)
            new[i] *= b**rem
    assert all(a*scale*x**3 == z for a,x,z in zip(c,changes,new))
    return new


def integer(v):
    assert v.denominator == 1
    return int(v)


def binary_switch(a, c, D, mods, labels):
    lam = D * denominator(c)
    M = lam**3
    # Separate only already available coprime modulus groups, by saturation.
    rem = M; parts = []
    for b in mods:
        v = 1
        while (g := gcd(b,rem)) != 1:
            v *= g; rem //= g
        parts.append(v)
    masks = []
    for j in (0,1):
        m, k = rem, 0
        for v,label in zip(parts, labels):
            if v > 1:
                k = crt(m,k,v,int(j == label)); m *= v
        masks.append(k + M)
    e,f = masks
    assert e*f % M == 0
    x,y = binary(c, -a*e*e*f//M,-a*e*f*f//M)
    v = (e, *(integer(lam*z) for z in x))
    w = (f, *(integer(lam*z) for z in y))
    C = (a,*c)
    assert polar(C,v,v,w)==polar(C,v,w,w)==0
    assert all(z%D == 0 for z in v[1:]+w[1:])
    return tuple(polar(C,z,z,z) for z in (v,w))


def binary_network():
    # Different hidden compositional groups select different disjoint routes.
    p = [5,11,17,23,29,41]
    A = [prod(q for j,q in enumerate(p) if i!=j) for i in range(6)]
    assert all(gcd(*(A[i] for i in S))>1 for S in combinations_with_replacement(range(6), 2))
    A = normalize(A,6)
    D = prod(p); routed = [0,0]
    for i,a in enumerate(A):
        labels=[]
        for q in p:
            usable=[k for k,v in enumerate(A) if v%q][:2]
            labels.append(usable.index(i) if i in usable else -1)
        outs = binary_switch(a,(2+i,7+i,12+i,19+i),D,p,labels)
        for j in range(2): routed[j] += outs[j]
    assert all(gcd(D,a)==1 for a in routed)
    print('Binary routing: six incompatible initial contents; both output values coprime to every anchor.')


def triple_control():
    c=(5,11,17); D=35; tc=29
    pairs=[(0,1,(2,3,7,13)),(0,2,(5,11,17,19)),(1,2,(23,29,31,37))]
    lam=D*lcm(*(denominator(weights) for _,_,weights in pairs))
    M=tc*lam**3
    m5=1; rest=M
    while rest%5==0: m5*=5; rest//=5
    rows = [[crt(m5,int(j==i),rest,int(j==(i+1)%3))+M for j in range(3)] for i in range(3)]
    C=list(c)
    def T(i,j,k): return sum(a*v[i]*v[j]*v[k] for a,v in zip(C,rows))
    K=T(0,1,2); assert K and K%M==0
    rows.append([lam,lam,-lam*(K//M)]); C.append(tc)
    assert T(0,1,2)==0
    for i,j,weights in pairs:
        r,s=T(i,i,j),T(i,j,j)
        assert r%lam**3==s%lam**3==0
        x,y=binary(weights,-r//lam**3,-s//lam**3)
        for a,b,h in zip(x,y,weights):
            w=[0]*3; w[i]=integer(lam*a); w[j]=integer(lam*b)
            assert w[i]%D==w[j]%D==0
            C.append(h); rows.append(w)
    assert all(T(i,j,k)==0 for i,j,k in combinations_with_replacement(range(3),3) if i!=k)
    assert [T(i,i,i)%5 for i in range(3)]==[a%5 for a in c]
    assert [T(i,i,i)%7 for i in range(3)]==[c[(i-1)%3]%7 for i in range(3)]
    print('Ternary routing: one nonzero XYZ term and six polar terms cancelled exactly; both CRT routings preserved.')


def theta_control():
    # E[2] on two copies of a d-cycle set. Frobenius is (k,b);
    # norm the local Weil signs over its geometric embeddings.
    from collections import Counter
    for d,h in ((2,2),(3,3),(4,2),(9,3)):
        for k,b in product(range(d), range(2)):
            n=2*d
            orbit={}; sizes=[]
            for i in range(n):
                if i in orbit: continue
                j=i; m=0
                while j not in orbit:
                    orbit[j]=len(sizes); m+=1
                    j=((j//2+k)%d)*2+((j%2+b)%2)
                sizes.append(m)
            # Bilinear matrix on residual-component squareclasses.
            cols=[0]*len(sizes)
            for i in range(n):
                a=orbit[i]; shifted=orbit[((i//2+d//h)%d)*2+i%2]
                cols[a]^=1<<a; cols[shifted]^=1<<a
            echelon={}
            for col in cols:
                while col and col.bit_length() in echelon: col ^= echelon[col.bit_length()]
                if col: echelon[col.bit_length()]=col
            rank=len(echelon)
            assert rank==(2*(d-d//h) if (k,b)==(0,0) else 0)
            if len(cols)<=6:
                counts=Counter()
                for u in range(1<<len(cols)):
                    v=0
                    for j,col in enumerate(cols):
                        if u>>j&1: v ^= col
                    for w in range(1<<len(cols)):
                        counts[(v&w).bit_count()%2]+=1
                assert counts[1] == (1<<(2*len(cols)))*(2**rank-1)//(2**(rank+1))
    # Schrödinger X,Z lifts of the two independent E[2] directions.
    for a,b in product(range(2), repeat=2):
        for i in (0,1):
            xz=(i^a,(-1)**(b*i)); zx=(i^a,(-1)**(b*(i^a)))
            assert xz[0]==zx[0] and xz[1]*zx[1]==(-1)**(a*b)
    print('Theta commutator: split-selector ranks, even-degree cancellation and exact binary commutator laws verified at d=2,3,4,9.')


def genus_one_control():
    for tail in product((2,5,8), repeat=5):
        vals={0}
        for a in tail: vals={(v+j*a)%9 for v in vals for j in (-1,0,1)}
        assert len(vals)==9
    head=(5,11); tail=(17,23,29,41,47)
    from math import isqrt
    for y in product(range(1,5),repeat=5):
        h=sum(a*v**3 for a,v in zip(tail,y))
        if h%9!=head[0]%9 or any(h%i==0 for i in range(2,isqrt(h)+1)): continue
        break
    else: raise AssertionError('missing ternary control')
    for ell in (*head,h):
        a,b=[v for v in (*head,-h) if v%ell]
        u=pow((-a*pow(b,-1,ell))%ell,(2*ell-1)//3,ell)
        assert (a+b*u**3)%ell==0
    assert pow((h*pow(head[0],-1,729))%729,81,729)==1
    assert any((head[0]*x**3-h)%729==0 for x in range(729))
    print(f'Every five-unit tail reaches all of Z/9; explicit ternary slice {head[0]}X³+{head[1]}Y³={h}Z³, tail={y}.')


if __name__=='__main__':
    binary_network(); triple_control(); theta_control(); genus_one_control()
