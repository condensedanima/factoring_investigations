"""CPython 3, stdlib. Expected: exact Fourier/pushforward agreement for 3 CRT rings,
exceptional twists included, and the bound after removing the exceptional set.
Finite examples only; run: python3 checks/cubic_twist_pushforward.py
"""
from cmath import exp
from math import gcd, sqrt, tau
from sys import version


def check(n):
    phase=[exp(1j*tau*i/n) for i in range(n)]; z=range(n); norm=sqrt(n)
    for d,Q,P in ((2,lambda x:x*x+3*x+2,lambda x:7*x*x+21*x+3),
                  (2,lambda x:x*x+2,lambda x:7*x*x+3*x+1),
                  (3,lambda x:x**3+5*x+2,lambda x:x**5+1)):
        y=[Q(x)%n for x in z]; b=[phase[P(x)%n]/norm for x in z]
        B=[sum(a*phase[t*v%n] for a,v in zip(b,y)) for t in z]
        fiber=[sum(b[x] for x in z if y[x]==k) for k in z]
        f=[sum(bt*phase[-k*t%n] for t,bt in enumerate(B))/n for k in z]
        assert max(abs(l-r) for l,r in zip(f,fiber))<1e-10
        assert max(map(abs,f))<=d*d/norm+1e-12
        if d==2:
            Bcut=[bt if gcd(t+7,n)==1 else 0j for t,bt in enumerate(B)]
            assert all(abs(abs(bt)-1)<1e-11 for bt in Bcut if bt)
            fc=[sum(bt*phase[-k*t%n] for t,bt in enumerate(Bcut))/n for k in z]
            assert max(map(abs,fc))<=9/norm+1e-12
    print(f'N={n}: quadratic, cubic and masked reciprocal transforms agree with bounds')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for n in (35,77,143): check(n)
