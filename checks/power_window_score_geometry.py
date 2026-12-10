"""CPython 3 stdlib. Finite orbit-energy and completion checks on actual residues.
Includes constant and one-prime degeneracies, adaptive windows and rank-three fits.
The finite gaps are controls for identities, not asymptotic predictions.
"""
from cmath import exp, pi
from math import gcd, lcm, log, sqrt
from platform import python_version


def powers(g,n):
    row=[1]; v=g%n
    while v!=1: row.append(v); v=g*v%n
    return row


def transform(vec):
    r=len(vec); roots=[exp(-2j*pi*j/r) for j in range(r)]
    return [sum(v*roots[j*t%r] for t,v in enumerate(vec))/r for j in range(r)]


def rank_control():
    n=91; sub=powers(2,n); r=len(sub); units=[u for u in range(1,r) if gcd(u,r)==1]
    assert r>=10 and len(units)<r-1
    names=sorted(sub); groups=[set(names[j::3]) for j in range(3)]
    basis=[[sqrt(r/len(cell))*(y in cell) for y in sub] for cell in groups]
    specs=list(map(transform,basis))
    for j in range(1,r):
        m=r//gcd(r,j); orbit=[k for k in range(1,r) if r//gcd(k,r)==m]
        for v in specs:
            actual=sum(abs(v[j*pow(a,-1,r)%r])**2 for a in units)/len(units)
            assert abs(actual-sum(abs(v[k])**2 for k in orbit)/len(orbit))<1e-12
    total=0; envelope=0; R=5
    for a in units:
        best=0
        envsq=sum(sum(R*abs(v[j*pow(a,-1,r)%r])/min(j,r-j) for j in range(1,r))**2 for v in specs)
        for H in range((r+R-1)//R,r//2+1):
            for t in range(r):
                deltas=[sum(w[a*(t+i)%r]-w[a*(t+i+H)%r] for i in range(H))/H for w in basis]
                # Exact supremum over the Euclidean unit ball of fitted coefficients.
                best=max(best,sum(x*x for x in deltas))
        assert best<=envsq+1e-11
        total+=best; envelope+=envsq
    bound=4*3*R**2*(1+log(r))**2/r*(r/len(units))**2
    assert total>0 and envelope/len(units)<=bound+1e-11
    print(f'rank-three subspace: r={r}, generator orbits and joint shift/width envelope verified')


def panels(p,q):
    n=p*q
    g=max((g for g in range(2,min(80,n)) if gcd(g,n)==1),key=lambda g:lcm(len(powers(g,p)),len(powers(g,q))))
    orbit=powers(g,n); r=len(orbit); H=max(1,r//4)
    def check(P,degree):
        vals=[P(y)%n for y in orbit]
        cp=len({x%p for x in vals})==1; cq=len({x%q for x in vals})==1
        seq=[exp(2j*pi*x/n) for x in vals]; spec=transform(seq)
        if not cp and not cq:
            assert max(map(abs,spec)) <= degree**2*sqrt(n)/r+1e-10
        if cp and cq: assert max(map(abs,spec[1:]))<1e-10
        sums=[0j]
        for v in seq*3: sums.append(sums[-1]+v)
        gap=max(abs(2*sums[t+H]-sums[t]-sums[t+2*H])/H for t in range(r))
        if cp!=cq: assert gap<=2*(q-1)/H+1e-11
        assert gap<=2/H*max(degree**2*sqrt(n)*(1+log(r)),q)+1e-10
        return gap
    cases=[(lambda y:7,1),(lambda y:p*y,1),(lambda y:q*y,1),
           (lambda y:(g+1)*y**2-g*y,2),(lambda y:y,1)]
    peaks=[check(f,d) for f,d in cases]
    # A raw nonlinear rule trained on the actual integers: choose the best
    # threshold of P(y) by an exact two-sample CDF, not a Fourier proxy.
    pp=lambda y:(g+1)*y*y-g*y
    left=[0]*n; right=[0]*n
    for y in orbit[:H]: left[pp(y)%n]+=1
    for y in orbit[H:2*H]: right[pp(y)%n]+=1
    a=mx=0
    for x,y in zip(left,right): a+=x-y; mx=max(mx,abs(a))
    assert 0<mx<=H
    print(f'N={n}, g={g}, H={H}: primitive and imprimitive completions; fitted quadratic threshold gap {mx}/{H}')


if __name__=='__main__':
    print('CPython',python_version()); rank_control(); panels(11,19); panels(17,23)
