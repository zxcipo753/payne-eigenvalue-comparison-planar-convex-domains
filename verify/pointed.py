"""Dirichlet-constrained clamped extrema in polynomial conformal charts.

All arithmetic is floating point. The extra constraints use Ritz eigenvectors,
so they do not confer rigorous upper bounds on the constrained continuum infima.
"""
from spectra import np,OUT,save,row
from conformal import powers,family,params
from scipy.linalg import eigh,qr
from scipy.sparse.linalg import eigsh,LinearOperator
import sys,time

def compute(f,N,k):
    W,G,H=powers(f,N)
    n=W.shape[1]
    rng=np.random.default_rng(223)
    def eig_op(n,fun,m):
        dtype=np.asarray(f).dtype
        op=LinearOperator((n,n),matvec=fun,dtype=dtype)
        vals,vec=eigsh(op,m,which='LA',v0=rng.normal(size=n),tol=2.e-12,ncv=max(28,3*m+3))
        ii=np.argsort(-vals)
        return 1./vals[ii],vec[:,ii]
    w=W.conj().T
    D,U=eig_op(n,lambda u:w@(W@u),k+2)
    # G G* gives the buckling mass against numerator norm 1.
    m=G.shape[0]
    g=G.conj().T
    # With Q=1 a Ritz Dirichlet eigenfunction is a combination of
    # disk differences. (g_source,phi)_disk=(grad u, grad phi)_disk.
    R=G[:,:n]@U[:,:k]
    H=H[:,np.any(H!=0,axis=0)]
    Q,_,_=qr(H,mode='economic',pivoting=True,check_finite=False)
    R-=Q@(Q.conj().T@R)
    Q2,L=qr(R,mode='economic',check_finite=False)
    assert np.min(abs(np.diag(L)))>1.e-8
    bases=np.column_stack((Q,Q2))
    bt=bases.conj().T
    def test(j,l):
        r=Q.shape[1]+j
        def proj(x):return x-bases[:,:r]@(bt[:r,:]@x)
        def op(x):
            v=proj(x)
            return proj(G@(g@v))
        return eig_op(m,op,l)[0]
    B=test(0,k)
    P=np.r_[B[0],[test(j,1)[0] for j in range(1,k)]]
    assert np.all(P<B*(1+2.e-8)), (P,B)
    assert np.min(np.diff(P))>-1.e-8
    return D[:k+1],B,P

def more_cases():
    for kind,f in family():yield kind,f
    # Convex hull of Herglotz functions convolved with a Fejer kernel.
    rng=np.random.default_rng(383)
    for i in range(60):
        m=rng.integers(2,10)
        L=rng.integers(6,19)
        a=rng.uniform(0,2*np.pi,m)
        x=rng.dirichlet(np.ones(m)*1.3)
        p=np.arange(1,L+1)
        val=2*(np.exp(1j*np.outer(p,a))@x)*(1-p/(L+1))
        yield 'mixed Fejer',np.r_[1.,val]

def process(N,k):
    t=time.time()
    path=OUT/f'pointed_{N}.jsonl'
    with path.open('w') as fp:
        for i,(kind,f) in enumerate(more_cases()):
            D,B,P=compute(f,N,k)
            res=row(kind,2,'Dirichlet-constrained conformal',dict(N=N,f=params(f)),D,B,k)
            res['P']=P.tolist()
            res['pointed_ratios']=(P/D[1:]).tolist()
            save(res,fp)
            if i%20==0 or np.any(P<D[1:]*(1-1e-5)):
                print(i,round(time.time()-t,2),kind,round(min(P/D[1:]),6),round(P[1]/D[2],6),flush=True)
if __name__=='__main__':
    process(*map(int,sys.argv[1:]))
