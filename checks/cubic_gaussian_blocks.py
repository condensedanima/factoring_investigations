"""CPython 3, stdlib. Compare full 35²,55²,65² sums at all twists to public
subtraction; expect residual squared norm 18, l1=10, six splitting labels.
Also compare explicit sums over N² to their predicted chirp/point/zero profiles.
"""
from cmath import exp
from math import cos, gcd, sqrt, tau
from sys import version


def check(n):
    n2=n*n; w=[exp(1j*tau*k/n2) for k in range(n2)]; wn=w[::n]
    row=[0j]*n
    for x in range(n2): row[x%n]+=w[x*(x*x-3)%n2]/n
    D=[abs(sum(c*wn[t*j%n] for j,c in enumerate(row)))**2 for t in range(n)]
    R=[v-(4+2*cos(tau*(2*t/n-4/n2))) for t,v in enumerate(D)]
    hats=[sum(v*wn[-t*k%n] for t,v in enumerate(R))/n for k in range(n)]
    labels=[k for k,v in enumerate(hats) if abs(v)>1e-9]
    assert len(labels)==6 and abs(sum(map(abs,hats))-10)<1e-8
    for k in labels: assert any(1<gcd(x,n)<n for x in (k,k-2))
    assert abs(sum(v*v for v in R)/n-18)<1e-9
    print(f'N={n}: ||D-D0||²=18, six usable labels {labels}')
    if n!=35: return
    # At e=2: a unit pivot, an all-divisible form descending to a chirp,
    # a point indicator descending to modulus N, and a top digit forcing zero.
    for A,B,C,T in ((1,3,1,2),(n,n,1,3),(0,n,1,2),(n,1,1,0)):
        vals=[sum(w[(A*x*x+(B+n*C*t)*x+n*T*t*t)%n2] for x in range(n2)) for t in range(n)]
        if A==1:
            scale=[w[(-(B+n*C*t)**2*pow(4,-1,n2)+n*T*t*t)%n2] for t in range(n)]
        elif B==1:
            assert max(map(abs,vals))<1e-8; continue
        elif A==n:
            scale=[wn[(T*t*t-(1+C*t)**2*pow(4,-1,n))%n] for t in range(n)]
        else:
            assert max(abs(v-(n2*wn[T*t*t%n] if (1+C*t)%n==0 else 0)) for t,v in enumerate(vals))<1e-8
            continue
        assert max(abs(v-vals[0]*s/scale[0]) for v,s in zip(vals,scale))<1e-8
    print('N² quadratic blocks: unit/descending chirps, point and zero pass')


if __name__=='__main__':
    print('CPython',version.split()[0])
    for n in (35,55,65): check(n)
