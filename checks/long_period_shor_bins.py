"""Direct finite QFTs versus the phase-grid/flag comparison, CPython 3 standard library.
Expected: commensurate grid has zero leakage; noncommensurate grids match by
amplitude, not only marginal probability. Trivial bins keep both work registers uniform.
"""
from cmath import exp
from itertools import product
from math import sqrt, tau
from sys import version


def case(N, g, Q, T):
    r = next(i for i in range(1, N+1) if pow(g, i, N) == 1)
    assert Q >= r*r and Q % T == 0
    er = [exp(1j*tau*h/r) for h in range(r)]
    eq = [exp(1j*tau*j/Q) for j in range(Q)]
    en = [exp(1j*tau*s/N) for s in range(N)]
    orbit = [(pow(g, a, N), pow(g, 2*a, N)) for a in range(r)]
    rows = [[sum(eq[a*j % Q] for a in range(t, Q, r))/Q for t in range(r)] for j in range(Q)]
    D = [[sum(row[t]*er[-h*t % r] for t in range(r)) for h in range(r)] for row in rows]
    leak = sum(abs(D[j][h])**2/r for j,h in product(range(Q),range(r)) if j*T//Q != h*T//r)
    assert all(abs(sum(abs(row[h])**2 for row in D)-1)<1e-11 for h in range(r))
    if Q % r == 0 or T == 1: assert leak < 1e-11
    elif T > 1: assert leak > 1e-8
    observed, comparison = 0., 0.
    for s, v in product(range(N), repeat=2):
        z = [en[(s*y+v*w) % N] for y,w in orbit]
        W = [sum(z[t]*er[h*t % r] for t in range(r))/(N*sqrt(r)) for h in range(r)]
        coarse, ideal = [0.]*T, [0.]*T
        for j, row in enumerate(rows):
            quantum = sum(x*y for x,y in zip(row,z))/N
            spectral = sum(x*y for x,y in zip(D[j],W))/sqrt(r)
            assert abs(quantum-spectral)<1e-11
            coarse[j*T//Q] += abs(quantum)**2
        for h, w in enumerate(W): ideal[h*T//r] += abs(w)**2/r
        assert abs(sum(coarse)-1/N**2)<1e-11
        observed += sum(abs(p-1/(T*N*N)) for p in coarse)/2
        comparison += sum(abs(x-y) for x,y in zip(coarse,ideal))/2
    imbalance = sum(abs(len(range(t,Q,r))/Q-1/r) for t in range(r))/2
    assert comparison <= sqrt(2*leak)+imbalance+1e-11
    if Q % r == 0 or T == 1: assert comparison < 1e-10
    if T == 1: assert observed < 1e-10
    print(f'N={N} r={r} Q={Q} T={T}: TV={observed:.6f}, grid-leakage={leak:.6f}')


def local_indices():
    from math import gcd, lcm
    for p,q in ((17,19),(17,97),(19,37)):
        leaves = []
        for z in (p,q):
            orders = [next(i for i in range(1,z) if pow(g,i,z)==1) for g in range(1,z)]
            for s in range(1,z):
                if (z-1)%s == 0:
                    assert s*sum((z-1)//o % s==0 for o in orders)==z-1
            leaves.append(orders)
        for op,oq in product(*leaves):
            assert lcm(op,oq)*gcd(p-1,q-1)*((p-1)//op)*((q-1)//oq)>=(p-1)*(q-1)
    print('local index divisibility counts and CRT order bounds agree')


if __name__ == '__main__':
    print('CPython', version.split()[0])
    for inp in ((15,1,16,1),(15,4,9,3),(15,2,20,5),(15,2,18,3),(21,2,64,4),(35,16,16,4),(21,2,64,1)):
        case(*inp)
    local_indices()
