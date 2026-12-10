"""CPython 3 stdlib. Enumerate product-mask fibers over F_13, including
square outputs with informative fourth-power class, and signed sums at F_11.
Expected: coset ranks <= number of products, conditional Fourier identity.
"""
from collections import Counter, defaultdict
from cmath import exp, pi
from itertools import product
from platform import python_version


def masks():
    p,g,n = 13,2,3
    mats = (((2,0,0),), ((1,1,1),(0,2,0)), ((2,4,6),(4,8,12)))
    for matrix in mats:
        groups = defaultdict(list)
        for s in product(range(2),repeat=n):
            law = Counter()
            for k in product(range(6),repeat=n):
                ex = [2*a+b for a,b in zip(k,s)]
                law[tuple(pow(g,sum(a*b for a,b in zip(row,ex)),p) for row in matrix)] += 1
            assert len(set(law.values())) == 1
            groups[frozenset(law)].append(s)
        supports = list(groups)
        assert len(supports) <= 2**len(matrix)
        assert all(a.isdisjoint(b) for i,a in enumerate(supports) for b in supports[:i])
        for bits in groups.values():
            offset = bits[0]
            kernel = {tuple(a^b for a,b in zip(x,offset)) for x in bits}
            assert all(tuple(a^b for a,b in zip(x,y)) in kernel for x in kernel for y in kernel)
        if len(matrix) == 1:
            assert len(supports)==2 and all(pow(val[0],6,p)==1 for sup in supports for val in sup)
    print('scalar product masks: identical-or-disjoint response supports, including all-square outputs')


def signs():
    p,keys = 11,(1,3,4,5,2,1)
    states = list(product((0,1),repeat=len(keys)))
    par = (0b100011,0b011101)
    def parity(bits,mask):
        return sum(b*((mask>>i)&1) for i,b in enumerate(bits))%2
    for j in range(1,p):
        vals = {s: exp(2j*pi*j*sum((1-2*b)*k for b,k in zip(s,keys))/p) for s in states}
        coef = [sum(((-1)**parity(s,w))*v for s,v in vals.items())/len(states)
                for w in (0,par[0],par[1],par[0]^par[1])]
        for a,b in product((0,1),repeat=2):
            out = [v for s,v in vals.items() if (parity(s,par[0]),parity(s,par[1]))==(a,b)]
            predicted = coef[0]+(-1)**a*coef[1]+(-1)**b*coef[2]+(-1)**(a+b)*coef[3]
            assert abs(sum(out)/len(out)-predicted)<1e-12
    print('all 10 nonzero frequencies and four affine parity classes agree')


if __name__ == '__main__':
    print('CPython',python_version())
    masks()
    signs()
