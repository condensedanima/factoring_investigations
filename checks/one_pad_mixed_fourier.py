"""CPython 3 stdlib. Exact finite root fibers and exhaustive small DFTs; direct
DFTs substitute for a fast Fourier learner only on these diagnostic instances.
No factor-free amplitude predictor is assumed in the positive control.
"""
from cmath import exp,pi
from collections import defaultdict
from math import cos,gcd
from platform import python_version


def run(r,s):
    n=r*s; U=[u for u in range(n) if gcd(u,n)==1]; phi=len(U)
    roots=defaultdict(list)
    for u in U:roots[u*u%n].append(u)
    h=1+r*((-2*pow(r,-1,s))%s); k=U[len(U)//3]; K=k*k%n
    unitwave=[exp(2j*pi*u/n) for u in range(n)]
    def A(p):return sum(abs(cos(2*pi*z/p)) for z in range(1,p))/(p-1)
    expected=A(r)*A(s)
    H=max(1,int(n**.5)//4); jwin=1
    while 4*H*jwin<n:jwin*=2
    for j in (1,jwin,n-1):
        def ideal(square):return 1 if sum(unitwave[j*z%n].real for z in roots[square])>0 else -1
        signs={z:ideal(z) for z in roots}
        corr=sum(signs[u*u%n]*unitwave[j*u%n] for u in U)/phi
        assert abs(corr-expected)<2e-13 and gcd(j,n)==1
        # The dependence of T(K,c) on c is a single real cosine, so its j
        # coefficient is signs[K]/4; perform the second transform explicitly.
        second=[signs[v*v*K%n]/4 if gcd(v,n)==1 else 0 for v in range(n)]
        spectrum=[sum(w*unitwave[-v*a%n] for v,w in enumerate(second))/n for a in range(n)]
        for w in roots[K]:
            assert abs(spectrum[-j*w%n]-expected*phi/(4*n))<2e-13
        listed=[(-a*pow(j,-1,n))%n for a,z in enumerate(spectrum) if abs(z)>=expected*phi/(8*n)]
        assert h*k%n in listed and gcd(h*k-k,n)==r
        assert {gcd(w-k,n) for w in listed if w*w%n==K}>={r,s}
    assert gcd(r,n)==r and gcd(s,n)==s
    window=abs(sum(unitwave[jwin*x%n]-unitwave[jwin*(x+H)%n] for x in range(H)))/H
    assert window>=2/pi
    wide=n//4
    gap=expected*sum(unitwave[x].real-unitwave[x+wide].real for x in range(wide))/(2*wide)
    assert gap>.2
    # An oriented packet has only the inactive-sign symmetry. Give the test
    # the chosen local root, so an unpromised global ± symmetry really fails.
    zlist=[(v, sum(unitwave[-(z*v)%n] for z in roots[K] if z%r==k%r)/2) for v in U]
    vals={w:sum(z*unitwave[w*v%n] for v,z in zlist)/n for w in roots[K]}
    assert abs(vals[k]-vals[h*k%n])<1e-12 and abs(vals[k]-vals[-k%n])>.03
    print(f'N={n}, primitive j=1,{jwin},N-1, corr={expected:.6f}, mixed-root gcds={r},{s}, window multiplier={window:.4f}')


if __name__=='__main__':
    print('CPython',python_version()); run(11,19); run(19,23); run(23,19)
