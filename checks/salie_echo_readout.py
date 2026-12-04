"""CPython 3, stdlib. Run python3 checks/salie_echo_readout.py; each block must print PASS.
Direct small exponential sums verify the identities, not a fast evaluator. The phase decoder
is tested separately with factored-input or synthetic oracles and worst-amplitude noise.
All numeric examples are small enough for binary64; the proof specifies arbitrary precision.
"""
from cmath import phase
from functools import cache
from math import cos, gcd, isqrt, pi, sin, sqrt
from sys import version
from paired_torus_gap import jac, leg


def wav(t,n):
    a=2*pi*(t%n)/n
    return complex(cos(a),sin(a))


def salie(n,a,b):
    return sum(jac(x,n)*wav(a*x+b*pow(x,-1,n),n) for x in range(1,n) if gcd(x,n)==1)


def torus(r,d):
    # All local projective representatives (x,1), plus (1,0).
    row=[0]*r; unweighted=[0]*r
    for x,y in [(x,1) for x in range(r)]+[(1,0)]:
        norm=(x*x-d*y*y)%r
        if norm:
            tr=2*(x*x+d*y*y)*pow(norm,-1,r)%r
            row[tr]+=leg(norm,r); unweighted[tr]+=1
    return row,unweighted


def direct():
    for r in (3,5,7,11,13,17,19,23,29,37,41):
        for d in range(1,r):
            row,u=torus(r,d); eps=leg(d,r)
            assert row==[leg(s+2,r)+eps*leg(s-2,r) for s in range(r)]
            assert u==[1+eps*leg(s*s-4,r) for s in range(r)]
        tau=sum(leg(x,r)*wav(x,r) for x in range(r))
        for b in range(1,r):
            rhs=tau*sum(wav(v,r) for v in range(r) if v*v%r==4*b%r)
            assert abs(salie(r,1,b)-rhs)<1e-9
    print('All finite-field trace fibers, singular traces and prime Salie controls PASS')
    for P,Q in ((3,5),(3,7),(5,13),(7,11),(7,13),(11,19),(13,17),(13,23),(9,5),(3,25),(5,49)):
        n=P*Q; root=(2*Q*pow(Q,-1,P)-1)%n; k=2*root%n
        E=[0.0]*n
        for t in range(n):
            E[t]=abs(salie(n,t,t))**2/(4*n)
            if gcd(t,n)==1:
                assert abs(E[t]-(wav(2*t,n).real+wav(k*t,n).real)**2)<1e-9
        if isqrt(P)**2==P or isqrt(Q)**2==Q:  # the torus tests below assume squarefreeness
            continue
        s=4*Q*pow(Q,-1,P)%n
        coeff=sum(v*wav(-s*t,n) for t,v in enumerate(E))/n
        assert abs(coeff-(.5-2/P)*(1-2/Q))<1e-9
        for sign in (-1,1):
            d=next(d for d in range(1,n) if leg(d,P)==sign and leg(d,Q)==-sign)
            rows=(torus(P,d)[0],torus(Q,d)[0]); invs=(pow(Q,-1,P),pow(P,-1,Q))
            for t in range(n):
                H=1
                for r,inv,row in zip((P,Q),invs,rows):
                    H*=sum(x*wav(j*t*inv,r) for j,x in enumerate(row))
                if gcd(t,n)>1:
                    assert abs(H)<1e-7 and abs(E[t])<1e-7
                    continue
                tau=(1 if n%4==1 else 1j)*sqrt(n)
                signed=sign*wav(k*t,n).imag-wav(2*t,n).imag
                assert abs(H/(2j*tau*jac(t,n))-signed)<1e-9
                split,other=(P,Q) if sign==1 else (Q,P)
                target=2+2*wav(4*t*pow(other,-1,split),split).real
                assert abs(E[t]+abs(H)**2/(4*n)-target)<1e-9
    # For the fixed signed phase state at t=1, a nonzero Fourier row can have proper gcd.
    assert gcd(10,35)==5 and abs(salie(35,1+10,1))>1e-4
    print('CRT signs in both orientations, exact conductor, proper-gcd coefficient and prime powers PASS')


def decode(n,oracle,mode):
    m=(n//512).bit_length()-1
    ds=[1<<i for i in range(m+1)]; seen={}
    class Factor(Exception): pass
    @cache
    def C(t):
        if t==0: return 1.0
        g=gcd(t,n)
        if g>1: raise Factor(g)
        v=oracle(t); seen[t]=1
        c=sqrt(max(v,0))-wav(2*t,n).real if mode=='intensity' else (v-2)/2
        return max(-1.0,min(1.0,c))
    try:
        s=next((d for d in ds if abs(C(d))<=.62),0)
        if s:
            angles=[(phase(complex(C(t),(C(abs(t-s))-C(t+s))/2))/(2*pi))%1 for t in ds]
            a=angles[-1]
            for obs in reversed(angles[:-1]):
                a=min((a/2,(a+1)/2),key=lambda u:abs((u-obs+.5)%1-.5))
            centers=(round(n*a),)
        else: centers=(0,n//2)
        labels={v%n for c in centers for v in range(c-256,c+257)}
        assert len(seen)<=3*len(ds) and all(0<t<=n//256 for t in seen)
        return ('anchor' if s else 'near'),labels
    except Factor as e:
        return 'gcd',e.args[0]


def decoder_controls():
    branches=set()
    for P,Q in ((1009,1013),(11,1229),(101**2,211),(3**4,1009),(10000141,18000067)):
        n=P*Q; root=(2*Q*pow(Q,-1,P)-1)%n
        for mode,k in [('intensity',2*root),('pooled',4*P*pow(P,-1,Q)),('pooled',4*Q*pow(Q,-1,P))]:
            for noise in (lambda t:-1,lambda t:1,lambda t:1 if (t.bit_count()%2) else -1):
                def oracle(t):
                    c=wav(k*t,n).real
                    return ((wav(2*t,n).real+c)**2+.01*noise(t) if mode=='intensity' else 2+2*c+.02*noise(t))
                branch,values=decode(n,oracle,mode); branches.add(branch)
                if branch=='gcd': assert 1<values<n and n%values==0
                else:
                    assert k%n in values or (-k)%n in values
                    if mode=='pooled': assert any(1<gcd(v,n)<n for v in values)
                    else:
                        vs=[pow(2,-1,n)*x%n for x in values]
                        assert any(v*v%n==1 and 1<gcd(v-1,n)<n for v in vs)
    # The near-half and near-zero fallback, with no root assumption about the synthetic tone.
    n=1000003
    for k in (0,1,n-1,n//2,n//2+1):
        b,vs=decode(n,lambda t:2+2*wav(k*t,n).real+.02,'pooled'); branches.add(b)
        assert b=='near' and k in vs
    # Force a nonunit difference/sum probe: the first dyadic passes; t+s=3 at t=2.
    b,g=decode(3*1009,lambda t:2.,'pooled'); branches.add(b)
    assert b=='gcd' and g==3
    assert branches=={'gcd','near','anchor'}
    print('Deterministic decoding, both noise signs, parity noise, three branches and both conductor orientations PASS')


if __name__=='__main__':
    print('CPython',version.split()[0]); direct(); decoder_controls()
