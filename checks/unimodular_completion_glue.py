"""python3 checks/unimodular_completion_glue.py (requires Sage's Python package).

After the five-to-six border: glue the rank-six lattice of signed determinant
2 times one/two distinct odd primes to an auxiliary binary lattice. Positive
Gram LLL followed by a bounded-coordinate null-vector search splits the
unimodular lattice. A capped auxiliary prime search returning None restarts
the border. The controls also use deliberately small public prime bands.
"""
from random import Random
from itertools import combinations, product
from sage.all import QQ, ZZ, block_diagonal_matrix, gcd, identity_matrix, matrix, vector, xgcd, kronecker_symbol, Mod, version, pari


def inertia(c):
    a = c.change_ring(QQ)
    pos = 0
    while a.nrows():
        i = next((j for j in range(a.nrows()) if a[j,j]), None)
        if i is None:
            i,j = next((i,j) for i in range(a.nrows()) for j in range(i) if a[i,j])
            t = identity_matrix(QQ,a.nrows())
            t[j,i] = 1
            a = t.transpose()*a*t
        a.swap_rows(0,i)
        a.swap_columns(0,i)
        pivot = a[0,0]
        pos += int(pivot>0)
        a = a[1:,1:] - a[1:,:1]*a[:1,1:]/pivot
    return pos,c.nrows()-pos


def bezout_column(row):
    coeff = []
    g = ZZ(0)
    for entry in row:
        g,r,s = xgcd(g,entry)
        coeff = [r*x for x in coeff] + [s]
    if g != 1:
        raise ValueError('expected a primitive covector')
    return vector(ZZ,coeff)


def unimodular_zero(a):
    """Find a zero of an integral rationally split unimodular form."""
    m = a.nrows()
    t = identity_matrix(QQ,m)
    for k in range(m):
        g = t.transpose()*a*t
        j = next((i for i in range(k,m) if g[i,i]), None)
        if j is None:
            i,j = next((i,j) for i,j in combinations(range(k,m),2) if g[i,j])
            t.set_column(i,t.column(i)+t.column(j))
            j = i
        t.swap_columns(j,k)
        g = t.transpose()*a*t
        for j in range(k+1,m):
            t.set_column(j,t.column(j)-(g[k,j]/g[k,k])*t.column(k))
    d = t.transpose()*a*t
    inv = t.inverse()
    p = inv.transpose()*matrix.diagonal(QQ,[abs(d[i,i]) for i in range(m)])*inv
    assert p.det()==1
    b = matrix(ZZ,pari((p*p.denominator()).change_ring(ZZ)).qflllgram().sage())
    r = b.transpose()*a*b
    for i in range(m):
        if r[i,i]==0:
            return b.column(i)
    for i,j in combinations(range(m),2):
        for sign in (-1,1):
            if r[i,i]+2*sign*r[i,j]+r[j,j]==0:
                return b.column(i)+sign*b.column(j)
    radius = 1
    while True:
        for v in product(range(-radius,radius+1),repeat=m):
            if max(map(abs,v))!=radius or next(x for x in v if x)<0:
                continue
            w = vector(ZZ,v)
            if w*r*w==0:
                return b*w
        radius += 1


def unimodular_plane(a):
    a = a.change_ring(ZZ)
    lift = identity_matrix(ZZ,a.nrows())
    cols = []
    while a.nrows():
        assert abs(a.det())==1
        u = unimodular_zero(a)
        u = vector(ZZ,[x//gcd(u.list()) for x in u])
        assert u*a*u==0
        cols.append(lift*u)
        if a.nrows()==2:
            break
        v = bezout_column(u*a)
        w = matrix(ZZ,[list(u*a),list(v*a)]).right_kernel().basis_matrix().transpose()
        a = w.transpose()*a*w
        lift = lift*w
    return matrix(ZZ,cols).transpose()


def glue(c, envelope, rng, *, band=None):
    """Return (zero of leading five-space, prime, gluing index), or None.

    envelope >= 8*(abs(det(c))//2) bounds the family of newly drawn
    determinants; at the theorem scale it is 100*B^2. No factorization of
    det(c) is used here. The caller promises its squarefree, v2=1 shape.
    """
    d = ZZ(c.det())
    mod = abs(d)
    odd = mod//2
    if c.nrows()!=6 or mod%4!=2 or envelope<8*odd:
        raise ValueError('wrong border or envelope')
    i,j = inertia(c)
    if min(i,j)<2:
        raise ValueError('rank-six signature cannot be balanced by two new variables')
    e = -1 if i==4 else 1
    adj = c.adjugate()
    while True:
        y = vector(ZZ,[rng.randrange(mod) for _ in range(6)])
        w = y*adj*y
        if gcd(w,d)==1:
            break
    m = 8*odd
    # Includes modulus odd=1. The Kronecker value depends only on this class.
    residue = next(r for r in ((-e*w)%odd+j*odd for j in range(8))
                   if r%2 and kronecker_symbol(-d,r)==1)
    lo = ZZ(band) if band is not None else ZZ(1) << (int(envelope).bit_length()**2)
    first = lo+(residue-lo)%m
    count = (2*lo-1-first)//m+1
    if count<=0:
        return None
    for _ in range(int(lo).bit_length()**2):
        l = ZZ(first+m*rng.randrange(count))
        if l.is_prime(proof=True):
            break
    else:
        return None
    b = ZZ(Mod(-d,l).sqrt())
    signed = e*l
    r = matrix(ZZ,[[signed,b],[b,(b*b+d)//signed]])
    assert r.det()==d and (w+signed)%d==0
    q = block_diagonal_matrix([c,r])
    glue_vector = vector(QQ,list(c.solve_right(y))+list(r.solve_right(vector(ZZ,[0,1]))))
    integral = (glue_vector*mod).change_ring(ZZ)
    rows = (mod*identity_matrix(ZZ,8)).stack(matrix(ZZ,[list(integral)]))
    basis = rows.row_module().basis_matrix().transpose()/mod
    gram = (basis.transpose()*q*basis).change_ring(ZZ)
    assert gram.det()==1 and abs(basis.det())*mod==1
    iso = basis*unimodular_plane(gram)
    assert iso.ncols()==4 and iso.rank()==4 and (iso.transpose()*q*iso).is_zero()
    coeff = iso[5:,:].right_kernel().basis()[0]
    v = iso*coeff
    assert any(v[:5]) and not any(v[5:]) and v*q*v==0
    return vector(QQ,v[:5]),l,mod


def controls():
    rng = Random(71413)
    # Both real imbalance signs, balanced signature, both parities of d/2,
    # single/double-prime determinants and a non-coordinate input five-space.
    diagonals = [(1,1,-1,-1,1,-14), (1,1,1,-1,1,-26), (-1,-1,-1,1,-1,34),
                 (1,-1,1,-1,-1,110), (-1,1,1,-1,-1,-154), (1,-1,1,-1,1,-2)]
    seen = set()
    for j,diag in enumerate(diagonals):
        c0 = matrix.diagonal(ZZ,diag)
        t = identity_matrix(ZZ,6)
        for _ in range(18):
            i,k = rng.sample(range(6),2)
            t.add_multiple_of_column(i,k,rng.choice([-2,-1,1,2]))
        c = t.transpose()*c0*t
        # Only require indefinite first five; chosen forms have >=2 each.
        env = 100*abs(c.det())
        result = glue(c,env,rng,band=None if j==5 else 3000*abs(c.det()))
        assert result is not None
        v,l,ind = result
        assert v*c[:5,:5]*v==0 and ind==abs(c.det()) and l.is_prime(proof=True)
        seen.add(inertia(c))
    assert seen=={(2,4),(3,3),(4,2)}
    print(f'{version()}: 6 integral gluings, unimodular 4-planes and nonzero rational intersections passed; signatures {sorted(seen)}')


if __name__=='__main__':
    controls()
