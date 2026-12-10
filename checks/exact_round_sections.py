"""Run: python3 checks/exact_round_sections.py (Python 3, SymPy).
Expected: quartic colorful cancellation, cubic parity, and complex two-boson
polarization pass. These fixtures test algebraic steps, not the universal bound.
"""
from sys import version
import sympy as s


def quartic_blocks():
    a, b, c = x = s.symbols('a b c', real=True)
    z = [s.Matrix(s.symbols(f'z{i}_0:3', real=True)) for i in range(4)]
    R = [s.eye(3), s.Matrix([[0,-1,0],[1,0,0],[0,0,1]]),
         s.Matrix([[0,0,1],[1,0,0],[0,1,0]]), s.eye(3)]
    old = [r.T*u for r,u in zip(R,z)]
    q = sum(y*y for y in x)
    g = [a**4+2*b**3*c, 3*b**4-a*b*c**2]
    g.append(-sum(g)); g.append((a-b+c)**4)
    # Three different polynomials (different orbit norms), one representative
    # each; the fourth color is unused. Working with weights 1,1,1,0 differs
    # from probability weights by the same scaling in all blocks.
    pure = sum(h.xreplace(dict(zip(x,u))) for h,u in zip(g,old))
    mixed = (z[1].dot(z[1])*(old[0][0]**2+2*old[0][0]*old[0][2])
             + z[2].dot(z[2])*(2*old[1][1]**2+3*old[0][2]**2
                                -2*old[0][0]*old[1][2]))
    cubic = z[2].dot(z[2])*(old[0][0]-old[1][2])
    subs = {sym: val for i,(u,r) in enumerate(zip(z,R))
            for sym,val in zip(u,r*s.Matrix(x) if i<3 else s.zeros(3,1))}
    assert s.expand(pure.xreplace(subs))==0
    remainder = a*a+2*b*b+3*c*c
    assert s.expand((pure+mixed).xreplace(subs)-q*remainder)==0
    assert s.expand(cubic.xreplace(subs)-q*(a-c))==0
    assert s.expand(sum(u.dot(u) for u in z).xreplace(subs)-3*q)==0
    # Quasi-roundness on the parameter three-plane is not yet roundness.
    assert remainder.subs({a:1,b:0,c:0})!=remainder.subs({a:0,b:0,c:1})
    h,k=s.symbols('h k',real=True)
    plane={a:h/s.sqrt(2),b:k,c:h/s.sqrt(2)}
    F=(pure+mixed).xreplace(subs).xreplace(plane)
    assert s.expand(F-2*(h*h+k*k)**2)==0
    assert s.expand(cubic.xreplace(subs).xreplace(plane))==0


def sym2(v,w):
    return s.Matrix([v[i]*w[i] if i==j else (v[i]*w[j]+v[j]*w[i])/s.sqrt(2)
                     for i in range(3) for j in range(i,3)])


def boson_polarization():
    v=s.Matrix([1,s.I,0])/s.sqrt(2); u=s.Matrix([0,0,1]); w=v.conjugate()
    F=s.Matrix.hstack(sym2(v,v),s.sqrt(2)*sym2(v,u),sym2(u,u))
    assert F.H*F==s.eye(3)
    P=F*F.H; X=F[:,0]*sym2(w,w).H
    A=2*P+3*(s.eye(6)-P)+X+X.H; B=-P+s.I*(X-X.H)
    assert A*B!=B*A and A*P!=P*A
    h,k=s.symbols('h k'); z=h*v+k*u
    coherent=sym2(z,z); y=s.Matrix([h*h,s.sqrt(2)*h*k,k*k]); I=s.eye(3)
    assert (coherent-F*y).applyfunc(s.expand)==s.zeros(6,1)
    for M,scalar in ((A,2),(B,-1)):
        assert (F.H*M*F).applyfunc(s.simplify)==scalar*I
        assert s.expand((coherent.H*M*coherent)[0]-scalar*(h*s.conjugate(h)+k*s.conjugate(k))**2)==0
    # All occupation diagonals, and even all coherent vectors with REAL
    # amplitudes, miss this nonzero Hermitian off-diagonal.
    hidden=s.Matrix([[0,0,s.I],[0,0,0],[-s.I,0,0]])
    observable=(y.H*hidden*y)[0]
    assert hidden.diagonal()==s.zeros(1,3)
    assert s.expand(observable.xreplace({s.conjugate(h):h,s.conjugate(k):k}))==0
    assert s.simplify(observable.subs({h:1,k:1+s.I}))==-4


if __name__=='__main__':
    quartic_blocks(); boson_polarization()
    print(f'Python {version.split()[0]}, SymPy {s.__version__}: quartic colorful cancellation, cubic parity, complex two-boson polarization passed')
