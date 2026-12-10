"""Run: python3 checks/all_ranks_quantum_turan.py. Standard library, exact.
Checks the elementary abelian Euler products and a jumping frame fiber;
expects all controls to pass. No numerical code-search or topology oracle.
"""
from itertools import product
from sys import version


def euler(p,a):
    zero=(0,)*a
    chars=set(product(range(p),repeat=a))-{zero}; reps=[]
    while chars:
        x=min(chars); chars.remove(x); reps.append(x)
        chars.discard(tuple((-t)%p for t in x))
    poly={zero:1}
    for x in reps:
        q={}
        for ex,c in poly.items():
            for i,v in enumerate(x):
                if not v: continue
                target=ex[:i]+(ex[i]+1,)+ex[i+1:]
                q[target]=(q.get(target,0)+c*v)%p
        poly={exp:c for exp,c in q.items() if c}
    return poly


def thresholds():
    for p,a in ((2,1),(2,2),(2,3),(3,1),(3,2),(5,1),(7,1)):
        r=p**a; poly=euler(p,a); weight=1 if p==2 else 2
        assert poly and all(weight*sum(ex)==r-1 for ex in poly)
        if (p,a)==(2,2): assert poly=={(2,1):1,(1,2):1}
        if (p,a)==(3,2): assert poly=={(1,3):1,(3,1):2} or poly=={(1,3):2,(3,1):1}
        for d in range(1,13):
            L=(d-1)*(r-1); n=d*(r-1)+L//2+1
            assert 2*(n-d*(r-1))-1>=L>2*(n-1-d*(r-1))-1
    for k,d in product(range(1,85),range(1,12)):
        r=1<<k.bit_length()
        n=(3*d-1)*k+1
        assert k+1<=r and 2*(n-d*(r-1))-1>=(d-1)*(r-1)
        blocks=[min(k,n-i) for i in range(0,n,k)]
        assert sum(blocks)==n and max(blocks)<k+1 and len(blocks)==(n+k-1)//k


def fiber_jumps():
    # V=span(I,diag(1,2,...,7)). For v=e1 vs v proportional to e1+e2,
    # the next-vector choices are spheres of distinct dimensions 11 vs 9.
    eig=list(range(1,8))
    def real_sphere_dimension(v):
        image=[[z for z in v],[a*z for a,z in zip(eig,v)]]
        rank=2 if any(image[0][i]*image[1][j]!=image[1][i]*image[0][j] for i in range(7) for j in range(i)) else 1
        return 2*(7-rank)-1
    assert [real_sphere_dimension(v) for v in ([1,0,0,0,0,0,0],[1,1,0,0,0,0,0])]==[11,9]
    # An actual 4-code on this space: the centre eigenvector, and equally
    # weighted pairs of disjoint eigenvectors symmetric about eigenvalue 4.
    supports=((3,),(0,6),(1,5),(2,4))
    assert sorted(i for group in supports for i in group)==list(range(7))
    assert all(sum(eig[i] for i in group)==4*len(group) for group in supports)


if __name__=='__main__':
    thresholds(); fiber_jumps()
    print(f'Python {version.split()[0]}: Euler classes at seven prime powers, threshold endpoints, jumping fibers, rank-four code passed')
