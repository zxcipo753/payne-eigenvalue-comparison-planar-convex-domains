"""Rational conformal dumbbells. Exact-in-form polynomial trial spaces.
F(z)=(z+b z^2)/(1-c z^2) maps D univalently if 0<=c<1, 2|b|<1+c.
F'=P/Q with P=1+2bz+cz^2 and Q=(1-cz^2)^2.
"""
from spectra import np,OUT,save,row
from conformal import base,loc,count,poly
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh,splu, LinearOperator
import sys
def gram(M):
    F=M.conj().T@M
    return ((F+F.conj().T)*.5).tocsc()

def eig(A,M,k,H=None):
    n=A.shape[0]
    rng=np.random.default_rng(717)
    if H is None:
        fact=splu(A)
        op=LinearOperator(A.shape,matvec=fact.solve,dtype=A.dtype)
    else:
        # Energy inverse restricted to the null space of H*. Saddle-point solve.
        nc=H.shape[1]
        F=sp.bmat([[A,H],[H.conj().T,None]],format='csc')
        fact=splu(F)
        def solve(rhs):
            return fact.solve(np.r_[rhs,np.zeros(nc)])[:n]
        op=LinearOperator(A.shape,matvec=solve,dtype=A.dtype)
    vals=eigsh(A,k=k+4,M=M,sigma=0.,OPinv=op,which='LM',return_eigenvectors=False,v0=rng.normal(size=n),ncv=max(40,3*k+12),tol=3e-12)
    return np.sort(vals)[:k]
def rational(P,Q,N,k):
    _,C,p,q=base(N)
    assert P[-1]!=0 and P[0]!=0
    # A normalized Dirichlet basis Q times H^1 differences. T(Q u) = Q T u.
    T=poly(Q,N+1)[:,loc(p+1,q)]
    W=poly(P,N+2)@C
    D=eig(gram(T),gram(W),k+1)
    # g=bar(P) v, harmonic-orthogonal, numerator ||Q v||^2, mass ||C^*g||^2.
    valid=np.flatnonzero(q>0)
    N2=N+len(P)-1
    _,C2,pp,qq=base(N2)
    R=poly(P,N2)[:count(N),:].tocsr()[valid,:]
    H=R[:,(pp==0)&(qq>0)].tocsc()
    H.eliminate_zeros()
    H=H[:,np.diff(H.indptr)>0]
    H=H@sp.diags(1/np.sqrt(np.asarray(H.multiply(H.conj()).sum(axis=0)).real.ravel()))
    F=(R@C2[:count(N2),:]).conj().T
    A=gram(poly(Q,N)[:,valid])
    B=eig(A,gram(F),k,H)
    return D,B

def lobes(c,b,N,k):
    assert 0<c<1 and abs(2*b)<1+c
    P=np.array([1.,2*b,c])
    Q=np.array([1.,0.,-2*c,0.,c*c])
    return rational(P,Q,N,k)
def main():
    N=int(sys.argv[1]);k=int(sys.argv[2])
    with (OUT/f'lobes_{N}.jsonl').open('w') as fp:
        for c in (.1,.2,.3,.35,.4,.45,.5,.55,.6,.65,.7,.75,.8,.825,.85,.875,.9,.925,.95):
            for b in (0.,.005,.03,.12,.25):
                D,B=lobes(c,b,N,k)
                r=row('rational dumbbell',2,'rational conformal Ritz',dict(N=N,b=b,c=c),D,B,k)
                save(r,fp)
                print(N,b,c,round(r['ratio2'],9),round(r['min_even_ratio'],9),r['argmin_even'],flush=True)
if __name__=='__main__':main()
