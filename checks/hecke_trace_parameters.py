"""python3 checks/hecke_trace_parameters.py. Exact Hasse polynomial/trace control.

Compare all Legendre parameters at p=7,11,17,59,823. At p=823 the nonsquare
supersingular packet consists of -1 and four inverse pairs, all of index
multiple of 3. Standard library only. No factoring conjecture or sampling.
"""
from platform import python_version
from fractions import Fraction


def packet(p):
    m=(p-1)//2
    coeff=[1]
    for j in range(1,m+1):
        coeff.append(coeff[-1]*(m-j+1)**2*pow(j*j,-1,p)%p)
    def value(x):
        h=0
        for a in reversed(coeff):
            h=(h*x+a)%p
        return h
    sq={j*j%p for j in range(1,p)}
    def chi(x):
        x%=p
        return (1 if x in sq else -1) if x else 0
    supersingular=set()
    for x in range(2,p):
        t=-sum(chi(u*(u-1)*(u-x)) for u in range(p))
        assert (t==0)==(value(x)==0)
        if t==0: supersingular.add(x)
    return supersingular - sq


def cusp_controls():
    # At cusp 0 lambda=1; at cusp 1 both lambda and 1-lambda have a pole;
    # at infinity lambda=0. Strip the known target width 2 throughout.
    js=(2,5,8,11,14)
    def entry(j,r,e,h):
        order=h if r<j else -e-h if r==j else e
        return order*Fraction(2**(2*min(r,j)),2**j)
    for j in js:
        for k in js:
            for e,h in ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)):
                val=sum(w*entry(k,r,e,h) for w,r in zip((1,-5,4),(j,j-1,j-2)))
                assert val==((-e-2*h)*2**j if j==k else 0)
                assert bool(val)==(j==k)
    print('All six cusp transforms: five separated columns individually isolated.')


if __name__=='__main__':
    cusp_controls()
    for p in (7,11,17,59,823):
        ns=packet(p)
        print(p, sorted(ns))
        if p==17: assert not ns
        if p==823:
            chosen={286,368,554,691}
            assert ns=={p-1}|chosen|{pow(z,-1,p) for z in chosen}
            assert all(pow(z,137,p)==p-1 for z in ns)
    print(f'CPython {python_version()}: Hasse roots agree with direct traces at all five primes; index-3 obstruction verified.')
