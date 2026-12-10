"""Run: python3 checks/rank_two_quantum_turan.py (SymPy). Expected: all controls pass.

Exact finite controls only. At n=2,5,8 use the hyperplane in the diagonal
system orthogonal to a zero-sum vector of strictly alternating signs, then
unitarily conjugate it. At n=5 test a genuinely noncommuting Hermitian
system, the conjugation on bilinear equations, and a pair satisfying all
off-diagonal equations but failing one required diagonal equality.
"""
import sys
import sympy as s


def inner(x,y):
    return s.expand((x.H*y)[0])


def compression(A,x,y):
    J=s.Matrix.hstack(x,y)
    return s.simplify(J.H*A*J)


def diagonal_boundary(n):
    # All coordinates matter, and neither codeword needs full support.
    h=[(1 if i%2==0 else -1)*(i+1) for i in range(n-1)]
    h.append(-sum(h))
    assert all(h) and min(h)<0<max(h)
    mass=sum(max(v,0) for v in h)
    x=s.Matrix([s.sqrt(s.Rational(max(v,0),mass)) for v in h]); y=s.Matrix([s.sqrt(s.Rational(max(-v,0),mass)) for v in h])
    # Nonreal, rational unitary Householder reflection.
    u=s.Matrix([1 if i%2==0 else s.I for i in range(n)])
    U=s.eye(n)-2*u*u.H/inner(u,u)
    x,y=U*x,U*y
    assert compression(s.eye(n),x,y)==s.eye(2)
    diag=s.Matrix([h]).nullspace()
    assert len(diag)==n-1
    for a in diag:
        B=U*s.diag(*a)*U.H
        assert compression(B,x,y)==s.eye(2)*sum(a[i]*max(h[i],0) for i in range(n))/mass
    # Restoring the missing diagonal constraint distinguishes the two lines.
    a=s.Matrix(h); B=U*s.diag(*a)*U.H
    C=compression(B,x,y)
    assert C[0,0]-C[1,1]==sum(v*v for v in h)/s.Integer(mass)


def incidence():
    e=s.eye(5)[:,0]; v0=s.Matrix([0,1,s.I,1,-s.I])/2
    x,y=e+v0,e-v0
    assert inner(x,y)==0 and inner(x,x)==inner(y,y)==2
    # Test the real form with a matrix that is neither real nor symmetric.
    A=s.Matrix([[1,1+s.I,0,0,2],[1-s.I,0,2,0,0],[0,2,0,s.I,0],[0,0,-s.I,3,1],[2,0,0,1,0]])
    w=y.conjugate()
    entry=(w.T*A*x)[0].expand()
    assert entry!=0 and entry!=s.conjugate(entry)
    assert inner(y,A*x)==entry and inner(x,A*y)==s.conjugate(entry)
    assert s.simplify((y.T*A*x)[0]-entry)!=0
    def ray(A,z): return inner(z,A*z)/inner(z,z)
    diff=ray(A,x)-ray(A,y)
    assert diff!=0 and diff==-(ray(A,e-v0)-ray(A,e+v0))
    # At the last admissible dimension d=n-1, allow noncommuting errors.
    # Couple the two lines differently to their common orthogonal complement.
    u=s.Matrix([0,1,s.I,-1,s.I])/2
    assert inner(u,u)==1 and inner(x,u)==inner(y,u)==0
    I=s.eye(5); B=x*u.H+u*x.H; C=s.I*(y*u.H-u*y.H); D=u*u.H+2*I
    assert B*C!=C*B
    assert s.Matrix.hstack(*(m.reshape(25,1) for m in (I,B,C,D))).rank()==4
    for M in (I,B,C,D):
        assert M==M.H
        assert (w.T*M*x)[0].expand()==0 and ray(M,x)==ray(M,y)
    E=x*x.H
    assert (w.T*E*x)[0].expand()==0 and ray(E,x)!=ray(E,y)


if __name__=='__main__':
    for n in (2,5,8): diagonal_boundary(n)
    incidence()
    print(f'Python {sys.version.split()[0]}, SymPy {s.__version__}: all rank-two incidence, compression and threshold controls passed')
