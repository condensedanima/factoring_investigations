"""Constructive hidden-CRT small roots. CPython, fpylll, cypari2/PARI.
CLI: python3 checks/weighted_hidden_crt.py N [--all-balanced] [--constant C]
Public input only. Default tests the fixed ratios 1 and 2/3, not all balanced factors.
See weighted_hidden_crt_controls.py for fixtures and comparison. Coefficients
are in increasing degree. Only the linear/quadratic case is implemented here.
"""
import argparse
from math import gcd, isqrt

from cypari2 import Pari
from fpylll import IntegerMatrix, LLL

pari = Pari()
X = pari('x')


def cell_radius(n):
    return max(1, isqrt(isqrt(isqrt(n**3))) // 16)


def multiplicity(n, width):
    m = 1
    while (4*m)**2 * 2**(6*m-1) * width**(8*m-2) >= n**(3*m-2):
        m += 1
    return m


def mixed(n, u, linear, quadratic):
    a = gcd(u+linear, n)
    b = gcd(u*u+quadratic[1]*u+quadratic[0], n)
    return a>1 and b>1 and a*b % n == 0


def small_mixed(n, center, width, linear=0, quadratic=(1, 0)):
    """All u in the cell with one hidden prime in f(u), the other in g(u).
    Requires N a balanced product of distinct odd primes; no primes are inputs.
    """
    if not 0 <= width <= cell_radius(n):
        raise ValueError('cell exceeds the certified radius')
    if width == 0:
        return [center] if mixed(n, center, linear, quadratic) else []
    m = multiplicity(n, width)
    dim = 4*m
    def lift(t): return (t+n//2) % n - n//2
    f = X + lift(center+linear)
    g = X**2 + lift(2*center+quadratic[1])*X + lift(center*(center+quadratic[1])+quadratic[0])
    basis = []
    for k in range(dim):
        w = 0
        while max(2*m-w, 0) + 2*max(m-w, 0) > k: w += 1
        a, b = max(2*m-w, 0), max(m-w, 0)
        degree = a + 2*b
        form = f**a * g**b
        row = [0]*(k-degree) + [int(form.polcoef(i))*n**w for i in range(degree+1)]
        # Center the triangular coefficient basis before column scaling. These
        # are integral row operations, not coefficientwise reduction modulo N.
        for i in reversed(range(k)):
            old = basis[i]; coeff = (row[i]+old[i]//2)//old[i]
            if coeff:
                for h, z in enumerate(old): row[h] -= coeff*z
        basis.append(row)
    scale = [width**i for i in range(dim)]
    matrix = IntegerMatrix.from_matrix([[row[i]*scale[i] for i in range(len(row))]+[0]*(dim-len(row)) for row in basis])
    LLL.reduction(matrix, delta=.99, eta=.501, method='wrapper')
    v = list(matrix[0])
    if dim*sum(c*c for c in v)*2**m >= n**(3*m):
        raise ArithmeticError('short-vector certificate failed')
    polynomial = pari.Polrev([z//s for z,s in zip(v,scale)])
    if polynomial.poldegree()==0: return []
    zs = [int(t) for t in pari.nfroots(None, polynomial) if t.denominator()==1 and abs(t)<=width]
    return sorted(center+z for z in zs if mixed(n,center+z,linear,quadratic))


def cells(lo, hi, width):
    """Inclusive cells, with no omissions at their touching endpoints."""
    if lo>hi: return
    for start in range(lo,hi+1,2*width+1):
        end = min(start+2*width,hi)
        yield (start+end)//2,(end-start+1)//2


def mixed_arc(n, lo, hi, linear=0, quadratic=(1,0)):
    return {v for mid,w in cells(lo,hi,cell_radius(n))
            for v in small_mixed(n,mid,w,linear,quadratic) if lo<=v<=hi}


def factor_relation(n, constant=1, all_balanced=False):
    """Split if the relation holds within N^(3/8) of either public center.
    With all_balanced, cover the rest of the balanced range as well.
    """
    width = cell_radius(n); limit = isqrt(isqrt(isqrt(n**3)))
    centers = (isqrt(n),isqrt(2*n//3))
    def inspect(c,w,lo,hi):
        for u in small_mixed(n,c,w,quadratic=(constant,0)):
            if lo<=u<=hi and 1<u<n and n%u==0: return u
    for distance in range(0,limit+width+1,2*width+1):
        for mid in centers:
            for c in ((mid,) if not distance else (mid-distance,mid+distance)):
                found = inspect(c,width,mid-limit,mid+limit)
                if found: return found
    if all_balanced:
        lo,hi = isqrt(n//2),isqrt(2*n)
        for c,w in cells(lo,hi,width):
            if any(abs(c-mid)+w<=limit for mid in centers): continue
            found = inspect(c,w,lo,hi)
            if found: return found
    return None


def quadratic_arc(n, lo, hi, target):
    """All solutions z^2=target in this public interval, no root supplied."""
    roots = set(); width = max(1,isqrt(n)//8)
    for c,w in cells(lo,hi,width):
        candidates = (0,) if not w else pari.zncoppersmith((X+c)**2-(target%n),n,w)
        for u in candidates:
            z = int(u)+c
            if lo<=z<=hi and (z*z-target)%n==0: roots.add(z%n)
    return roots


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int)
    parser.add_argument('--all-balanced',action='store_true')
    parser.add_argument('--constant',type=int,default=1)
    args = parser.parse_args()
    print(factor_relation(args.N,args.constant,args.all_balanced))
