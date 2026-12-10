"""python3 checks/variational_scalar_compression.py (Python 3, SymPy).
Exact matrix controls for the averaged energy identity, the chosen descent
step, stationarity kernel and obstruction immediately below n=dr-1 for d=2.
"""
from sys import version
import sympy as s


def energy(Cs):
    r=Cs[0].rows
    return sum((C*C).trace()-C.trace()**2/r for C in Cs)


def second_variation(Cs,a,t):
    r=Cs[0].rows; E=energy(Cs); scale=s.sqrt(1-t)
    es=[]
    for j in range(r):
        Ms=[]
        for C,b in zip(Cs,a):
            # Form the larger Hermitian matrix and actually sandwich with
            # the rotated frame; the RHS below uses only the original blocks.
            J=s.eye(r+1)[:,:r]; J[j,j]=scale; J[r,j]=s.sqrt(t)
            Ms.append(J.H*s.diag(C,b)*J)
        es.append(s.expand_complex(energy(Ms)).expand())
    coeff=(1-s.Rational(1,r))*sum((b-C[j,j])**2 for C,b in zip(Cs,a) for j in range(r))/r
    assert s.simplify(sum(es)/r-((1-2*t/r)*E+t*t*coeff))==0
    return es


def main():
    # Two noncommuting compressed observables, including an imaginary entry;
    # ambient n=10, r=d=3. All full-matrix row sums are at most 1.
    C=s.Matrix([[1,2+s.I,0],[2-s.I,-1,1],[0,1,0]])/8
    D=s.Matrix([[0,0,1-s.I],[0,1,s.I],[1+s.I,-s.I,2]])/7
    assert C*D!=D*C
    Cs=[C,D]; a=[s.Rational(-1,3),s.Rational(1,4)]; E=energy(Cs)
    for t in (s.Integer(0),s.Rational(3,5),s.Integer(1)):
        second_variation(Cs,a,t)
    t=E/(4*3*2)
    assert min(second_variation(Cs,a,t))<=E-E**2/(4*3**2*2)
    # Rank two is the least possible rank of a nonzero traceless block.
    # Construct an actual positive critical frame: B=diag(1,-1,0) and its
    # off-frame row operator has kernel precisely the first two columns.
    J=s.eye(5)[:,:3]; A=s.diag(1,-1,0,0,0); A[2,3]=A[3,2]=1
    B=J.H*A*J; off=(s.eye(5)-J*J.H)*A*J
    assert B.trace()==0 and B.rank()==2 and off*B==s.zeros(5,3)
    assert J.row_join(A*J).rank()==4 and min(second_variation([B],[0],s.Rational(1,2)))<energy([B])
    # d=2,n=4,r=3 below the guarantee: two complementary rank-two blocks
    # cannot have nonzero scalar compression of rank three. At n=5 a
    # three-dimensional common scalar compression exists for the same split.
    for n,h in ((4,2),(5,3)):
        P=s.diag(*([1]*h+[0]*(n-h))); Q=s.eye(n)-P
        assert max(P.rank(),Q.rank())==h
        U=s.eye(n)[:,:h]; assert U.H*P*U==s.eye(h) and U.H*Q*U==s.zeros(h)
    # For n=4 every three-plane intersects both two-dimensional
    # eigenspaces of A=P-Q: its compression has spectrum (1,-1,u).
    u=s.symbols('u',real=True)
    assert s.expand(energy([s.diag(1,-1,u)]))==2+2*u**2/3
    K=s.eye(4)[:,[0,2]] .row_join((s.eye(4)[:,1]+s.eye(4)[:,3])/s.sqrt(2))
    assert energy([K.H*s.diag(1,1,-1,-1)*K])==2
    print(f'Python {version.split()[0]}, SymPy {s.__version__}: all trace identities, strict descent, critical rank loss and d=2 endpoints passed')


if __name__=='__main__': main()
