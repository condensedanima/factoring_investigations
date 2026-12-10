"""Small reference calculation; not the compact Lenstra--Silverberg algorithm.
Run python3 checks/prime_conductor_resolvent.py with Sage available. Check the
Gauss norm, every t-adic ideal exponent and the calibrated action of known
prime factors on the actual cyclotomic periods (including wild 2-power cases).
"""
from math import gcd
from platform import python_version
from random import Random

from sage.all import CyclotomicField, GF, PolynomialRing, ZZ
from sage.version import version
from aligned_class_proposal import factored
from bounded_prime_threshold_szk import elllog,primitive,pp


def reference(t,d,rng):
    K=CyclotomicField(d)
    z=K.gen()
    xi=pow(primitive(t),(t-1)//d,t)
    coeff=[K(0)]+[z**(-elllog(t,d,x)%d) for x in range(1,t)]
    a=[K(1)]+[K(0)]*(t-1)
    seed_powers={}
    for k in range(1,d+1):
        a=[sum(a[(i-j)%t]*coeff[j] for j in range(1,t)) for i in range(t)]
        if k<d and d%k and ZZ(k).is_prime():
            seed_powers[k]=a
    assert all(x==a[1] for x in a[1:])
    beta=a[0]-a[1]
    assert beta*beta.conjugate()==t**d
    image=K.ideal(beta)
    J=K.ideal(1)
    for k in range(1,d):
        if gcd(k,d)==1:
            P=K.ideal(t,z-pow(xi,k,t))
            J*=P**k
    assert image==J
    roots={s*z**k for s in (1,-1) for k in range(d)}
    ram=K.ideal((1-z)**d)
    assert [eta for eta in roots if eta*beta-(-1)**d in ram]==[K(1)]
    for b,power in seed_powers.items():
        conj=[K(0)]+[z**(b*elllog(t,d,(-j)%t)%d) for j in range(1,t)]
        numer=[sum(power[(i-j)%t]*conj[j] for j in range(1,t)) for i in range(t)]
        assert all(x==numer[1] for x in numer[1:])
        x=(numer[0]-numer[1])/t
        cb=z**(b*elllog(t,d,b)%d)
        sigma_beta=K.hom([z**b])(beta)
        assert [eta for eta in roots if (eta*x)**d*sigma_beta==beta**b and eta*x-cb in K.ideal(b)]==[K(1)]
    h=next(pp(d))[0]
    M=t*d*h*h
    checked=set()
    for _ in range(12):
        m,fac=factored(M,rng)
        if gcd(m,M)!=1: continue
        read=0
        for prime,e in fac.items():
            r=int(prime)
            S=PolynomialRing(GF(r),'X'); X=S.gen()
            Q=S.quotient(sum(X**k for k in range(t)),names=('u',)); u=Q.gen()
            periods=[sum(u**k for k in range(1,t) if elllog(t,d,k)==j) for j in range(d)]
            delta=periods.index(periods[0]**r)
            assert all(periods[j]**r==periods[(j+delta)%d] for j in range(d))
            read+=e*delta
            checked.add(r)
        assert read%d==elllog(t,d,m)
    assert checked
    print(f'd={d}, t={t}: Gauss ideal, norm, exact phase and lifts, Frobenius at {len(checked)} known primes passed')


if __name__=='__main__':
    print('Python',python_version(),'Sage',version)
    seeded=Random(48171)
    for t,d in [(7,2),(7,3),(13,4),(11,5),(17,8),(19,9)]:
        reference(t,d,seeded)
    from bounded_prime_threshold_szk import crt
    for t,d in ((13,6),(37,12),(73,18)):
        for x in range(1,t):
            pieces=[(elllog(t,m,x),m) for _,m in pp(d)]
            assert crt(pieces)==elllog(t,d,x)
    print('Three mixed-degree orientation checks passed.')
