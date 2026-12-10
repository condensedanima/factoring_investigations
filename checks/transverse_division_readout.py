"""python3 checks/transverse_division_readout.py; standard Python 3.
E:y²=x³+x+b with a transverse nilpotent b. The two first jets produce proper
gcds at N=437,2537; numerical branch cutoffs 4,10,22 give the displayed factors.
"""
from functools import cache
from math import comb, gcd
from platform import python_version


class Jet:
    def __init__(self, n, cap):
        self.n, self.cap = n, cap

    def const(self, x):
        return (x % self.n,) + (0,)*self.cap

    def lin(self, x, y):
        return (x % self.n, y % self.n) + (0,)*(self.cap-1)

    def add(self, *polys):
        return tuple(sum(col) % self.n for col in zip(*polys))

    def scale(self, p, k):
        return tuple(a*k % self.n for a in p)

    def mul(self, p, q):
        c = [0]*(self.cap+1)
        for i, a in enumerate(p):
            if a:
                for j in range(self.cap+1-i):
                    c[i+j] += a*q[j]
        return tuple(v % self.n for v in c)

    def inv(self, p):
        a = pow(p[0], -1, self.n)
        q = [a]
        for i in range(1, self.cap+1):
            q.append(-a*sum(p[j]*q[i-j] for j in range(1,i+1)) % self.n)
        return tuple(q)


def coords(A, x, b, n):
    add, m, c, k = A.add, A.mul, A.const, A.scale
    def sq(v): return m(v, v)
    def cb(v): return m(v, sq(v))
    x2, x3 = sq(x), cb(x)
    f = add(x3, x, b)
    d3 = add(k(sq(x2),3), k(x2,6), k(m(x,b),12), c(-1))
    d4 = k(add(sq(x3), k(sq(x2),5), k(m(x3,b),20),
               k(x2,-5), k(m(b,x),-4), k(sq(b),-8), c(-1)), 2)
    base, y4 = (c(0),c(1),c(1),d3,d4), k(sq(f),16)
    @cache
    def d(t):
        if t < 5:
            return base[t]
        h = t//2
        if t&1:
            a, z = m(d(h+2),cb(d(h))), m(d(h-1),cb(d(h+1)))
            if h&1: z=m(y4,z)
            else: a=m(y4,a)
            return add(a,k(z,-1))
        return m(d(h),add(m(d(h+2),sq(d(h-1))),k(m(d(h-2),sq(d(h+1))),-1)))
    inv2 = sq(A.inv(d(n)))
    u = add(x,k(m(m(f,inv2),m(d(n+1),d(n-1))),-4))
    return d(n), u, m(d(2*n),sq(inv2))


def run():
    hits = []
    for n, w, idx, value in ((437,4,1,253), (2537,3,0,774)):
        A = Jet(n,1)
        psi,u,v = coords(A,A.const(w),A.lin(0,1),n)
        assert (psi,u,v)[idx][1] == value
        H = Jet(n*n,1)
        psix = coords(H,H.lin(w,1),H.const(0),n)[0]
        assert psix[1] % n == 0
        B = (psix[1]//n)*pow(psi[0],-1,n) % n
        f = w**3+w
        assert (2*u[1]+6*f*v[0]*B+3*u[0]**2+2) % n == 0
        assert (8*psi[1]-3*psi[0]*(u[0]-4*f*B*B)) % n == 0
        hits.append((n,value,gcd(n,value)))
    for r, s, expected in ((7,11,33),(19,23,230),(43,59,2478)):
        n, i = r*s, (r+1)//2
        A = Jet(n,i)
        v = coords(A,A.const(0),A.lin(0,1),n)[2]
        assert all(t == 0 for t in v[:i]) and v[i] == expected
        h = (r-3)//4
        assert v[i] % r == s*h*comb(2*h+1,h) % r and gcd(n,v[i]) == s
        hits.append((n,v[i],s))
    print(f'Python {python_version()}; fixed transverse jets and numerical branch cutoffs (N, residue, gcd): {hits}')


if __name__ == '__main__':
    run()
