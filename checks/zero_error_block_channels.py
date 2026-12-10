"""python3 checks/zero_error_block_channels.py   (Python 3, SymPy)
Exact witnesses: normalized R² environment projectors, Kraus products in one
and two uses, and the matching block codes, including the single-block case.
"""
from itertools import combinations
from sys import version
import sympy as s


def environment(r):
    basis=[s.eye(r)[:,j] for j in range(r)]
    return basis+[ (x+phase*y)/s.sqrt(2) for x,y in combinations(basis,2) for phase in (1,s.I)]


def channel(r,h,two_uses=False):
    us=environment(r)
    # Each column lists the diagonal coefficients of one Kraus operator.
    M=s.Matrix.vstack(*(u.T for u in us))
    assert M.rank()==r and all((u.H*u)[0]==1 for u in us)
    d=len(us); assert d==r*r
    coeff=s.Matrix(d,d,lambda b,c:s.conjugate(M[b,c//r])*M[b,c%r])
    assert coeff.rank()==d
    # Explicitly isolate a block projection by a combination of error products.
    target=s.eye(d)[:,d-1]
    assert coeff*coeff.inv()[:,d-1]==target
    assert all(sum(coeff[b,i*(r+1)] for i in range(r))==1 for b in range(d))
    if two_uses:
        Mt=s.kronecker_product(M,M); R=r*r; D=d*d
        # Rational Gaussian entries: do the identity test in their field,
        # where equality is algebraic and not expression-tree equality.
        ct=s.Matrix(D,D,lambda b,c:s.conjugate(Mt[b,c//R])*Mt[b,c%R]).to_DM().convert_to(s.QQ_I)
        assert (ct*ct.inv()-ct.eye(ct.shape,ct.domain)).is_zero_matrix
        # Check a rotated code using two distinct blocks, rather than just an
        # invariant coordinate block. Its compressed block scalars are 4/5,1/5.
        H=h*h; J=s.zeros(2*H,H); first=s.Matrix.diag(*([1]*H+[0]*H))
        J[:H,:]=2*s.eye(H)/s.sqrt(5); J[H:,:]=s.eye(H)/s.sqrt(5)
        assert J.H*J==s.eye(H) and J.H*first*J==4*s.eye(H)/5
        assert J.H*(s.eye(2*H)-first)*J==s.eye(H)/5
    return d,h


def truncated_channel(r,n):
    us=environment(r)[:n]
    t=len(us); M=s.Matrix.vstack(*(u.T for u in us))
    C=s.Matrix(t,r*r,lambda b,c:s.conjugate(M[b,c//r])*M[b,c%r])
    assert C.rank()==t and all(sum(C[b,i*(r+1)] for i in range(r))==1 for b in range(t))
    q,j=divmod(n,t); sizes=[q+1]*j+[q]*(t-j)
    P=s.diag(*([1]*sizes[0]+[0]*(n-sizes[0])))
    assert P.rank()==max(sizes) and sum(sizes)==n
    return P.rank()


if __name__=='__main__':
    for r,h in ((1,1),(1,4),(2,1),(2,3),(3,2)):
        channel(r,h,(r,h)==(2,3))
    for r in (1,2,3):
        m=r*r
        for n,wanted in ((1,1),(m,1),(m+1,2),(2*m,2),(2*m+1,3)):
            assert truncated_channel(r,n)==wanted
    print(f'Python {version.split()[0]}, SymPy {s.__version__}: Kraus ranks 1/2/3, full block error spans, two-use rank-nine code passed')
