"""Exact finite witnesses for indefinite-compression-quadratic-hasse.md. Python 3.9+, no dependencies.
Run: python3 checks/indefinite_compression.py. Expected: s=2,3,7 pass both tilts and the collapsed-frame control.
The constructed systems need not be smooth off the target: they exercise the stronger pencil-rank theorem.
"""
from fractions import Fraction as Q


def add(x,y,t=1):
    z=x.copy()
    for k,v in y.items():
        z[k]=z.get(k,0)+t*v
    return {k:v for k,v in z.items() if v}


def rank(rows):
    piv={}
    for d in rows:
        u={k:Q(v) for k,v in d.items() if v}
        while u:
            k=min(u)
            if k not in piv:
                piv[k]={i:v/u[k] for i,v in u.items()};break
            u=add(u,piv[k],-u[k])
    return len(piv)


def fixture(s):
    L=3*s+1; R=8*s*s+3*s; eps=Q(1,64**2)
    w=Q(1,2*s); b=(s-1)*w*w
    coeff=[(1-b)/(1+b)]+[2*w/(1+b)]*(s-1)
    assert sum(c*c for c in coeff)==1
    mu=[Q(1)]+[Q((-1)**i*(i+1)) for i in range(1,s)]
    pts=[]
    for block in range(3):
        u=[mu.copy() for _ in range(s)]
        for j in range(s-1):
            h=1+(j+block)%(s-1); d=1+block+j
            u[j][h]+=d; u[-1][h]-=d*coeff[j]**2/coeff[-1]**2
        pts+=u
    pts.append(mu)
    start=s+1; end=start+(s+1)*L
    # Attach R+s-1 coordinates with coefficients on a moment curve. Every
    # nonzero degree-(s-1) polynomial has at most s-1 distinct roots, so
    # this diagonal summand alone gives minimum geometric pencil rank R.
    tail=R+s-1
    def cov(i,u):
        d={}
        def inc(j,a):
            if a:d[j]=d.get(j,0)+a
        for j,v in u.items():
            if j==0: inc(1+i,v)
            elif j<start:
                if j==1+i: inc(0,v)
            elif j<end:
                h,k=divmod(j-start,s+1); base=start+h*(s+1)
                if k==0: inc(j,pts[h][i]*v); inc(base+1+i,v)
                elif k==1+i: inc(base,v)
            else: inc(j,(1+j-end)**i*v)
        return {k:a for k,a in d.items() if a}
    def pair(i,x,y):return sum(a*y.get(j,0) for j,a in cov(i,x).items())
    # A pencil member with exactly s-1 distinct roots on the tail attains
    # the worst rank count there, not just a randomly full-rank instance.
    roots=range(1,s); survivors=sum(all(i!=j for j in roots) for i in range(1,tail+1))
    assert survivors==R
    for delta in (Q(0),Q(1,137)):
        t=[Q(0)]+[delta*(i+1) for i in range(1,s)]
        ray=[a+b for a,b in zip(mu,t)]
        y={0:1,**{1+i:-eps*a/2 for i,a in enumerate(ray)}}
        # Rational deformation tilts the annihilating rows and moves the
        # real frame. Leaving the original frame fixed would fail.
        vs=[]
        for h in range(L):
            a=start+h*(s+1);vs.append({a:Q(1),**{a+1+i:u/2 for i,u in enumerate(t) if u}})
        frame=[y]
        for block in range(3):
            v={}
            for j,c in enumerate(coeff):v=add(v,vs[s*block+j],c)
            frame.append(v)
        frame.append(vs[-1])
        for i in range(s):
            G=[[pair(i,x,z) for z in frame] for x in frame]
            assert all(G[k][j]==(ray[i]*(-eps if not k else 1) if k==j else 0) for k in range(5) for j in range(5))
        assert rank([cov(i,u) for u in frame for i in range(s)])==5*s
        z=add(y,frame[1],Q(1,64))
        assert all(pair(i,z,z)==0 for i in range(s)) and max(abs(a) for j,a in z.items() if j)>0
        assert max(abs(a) for j,a in z.items() if j)<Q(1,32)
        assert pair(0,z,frame[1])!=0
        def hcov(j,u):return add(cov(j,u),cov(0,u),-ray[j])
        for k in range(5):
            previous=[hcov(i,u) for u in frame[:k] for i in range(1,s)]
            assert rank(previous+[hcov(i,frame[k]) for i in range(1,s)])==len(previous)+s-1
        collapse=[*frame[:4],frame[3]]
        assert rank([cov(i,u) for u in collapse for i in range(s)])==4*s
        if delta:
            # At an old frame vector the tilted subpencil is genuinely nonzero.
            original={start+(L-1)*(s+1):Q(1)}
            assert pair(1,original,original)-ray[1]*pair(0,original,original)!=0
    print(f's={s}, collective rank >= {R}: two rational frames, signature (4,1), transverse flag, nearby exact zero, singular control passed')


def transverse_center():
    # Q=2xy+2zw+u²−t²: the target in a second hyperbolic plane
    # is invisible to both members of the first pair.
    basis=[tuple(int(i==j) for i in range(6)) for j in range(6)]
    e,f,target=basis[:3]
    def B(x,y):
        return x[0]*y[1]+x[1]*y[0]+x[2]*y[3]+x[3]*y[2]+x[4]*y[4]-x[5]*y[5]
    centers=[e,f]+[tuple(x+z-Q(B(w,w),2)*y for x,y,z in zip(e,f,w)) for w in basis[2:]]
    assert B(e,target)==B(f,target)==0 and all(B(v,v)==0 for v in centers)
    assert rank([dict(enumerate(v)) for v in centers])==6 and any(B(v,target) for v in centers)


if __name__=='__main__':
    transverse_center()
    for s in (2,3,7):fixture(s)
    print('All indefinite compression controls passed.')
