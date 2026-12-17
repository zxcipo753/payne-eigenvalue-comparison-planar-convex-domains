"""Disk pullback via Zernike recurrences. Independent conforming spectra.
f = F' is polynomial and the domains are F(unit disk).
Both Ritz quotients use exact polynomial integration in exact arithmetic.
Run in floating point, so the printed comparisons are screens only.
"""
from spectra import np,OUT,save,row,ball,pi
from scipy import sparse as sp
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh,LinearOperator
from functools import lru_cache
import sys, json

def count(N):return (N+1)*(N+2)//2
def loc(p,q):return (p+q)*(p+q+1)//2+p
@lru_cache(maxsize=50)
def base(N):
    n=np.repeat(np.arange(N+1),np.arange(1,N+2))
    j=np.arange(len(n))
    p=j-n*(n+1)//2
    q=n-p
    i=(q>0)
    # Multiplication by z on L2-orthonormal complex Zernike modes.
    Z=sp.csc_matrix((np.r_[(p+1)/np.sqrt((n+1)*(n+2)),q[i]/np.sqrt(n[i]*(n[i]+1))],(np.r_[loc(p+1,q),loc(p[i],q[i]-1)],np.r_[j,j[i]])),shape=(count(N+1),len(n)))
    # Embedding H^1_0 -> L2 in the H1-orthonormal Zernike differences.
    C=sp.csc_matrix((np.r_[.5/np.sqrt((n+1)*(n+2)),-.5/np.sqrt((n+2)*(n+3))],(np.r_[j,loc(p+1,q+1)],np.r_[j,j])),shape=(count(N+2),len(n)))
    return Z,C,p,q

def poly(f,N):
    M=sp.eye(count(N),format='csc',dtype=np.asarray(f).dtype)*f[-1]
    for i in range(len(f)-2,-1,-1):
        Z=base(N+len(f)-2-i)[0]
        M=Z@M+f[i]*sp.eye(Z.shape[0],count(N),format='csc')
    M.eliminate_zeros()
    return M

def powers(f,N):
    F=poly(f,N+2)
    Z,C,p,q=base(N)
    W=F@C
    # v in L2(D) polynomial of degree N; g=conj(f) v is perpendicular to harmonic modes.
    # Analytic test z^m f for m=0..N span the analytic rows. Removing all of
    # them is valid since f(0)!=0 (triangular). Impose anti rows through N+deg f.
    Wb=(poly(f,N+len(f)-1)[:count(N),:]).tocsr()
    _,C2,pp,qq=base(N+len(f)-1)
    valid=np.flatnonzero(q>0)
    H=Wb[valid,:][:,(pp==0)&(qq>0)].toarray()
    Wb=(Wb@C2[:Wb.shape[1],:])[valid,:].tocsc()
    return W,Wb,H

def solve(f,N,k):
    W,Wb,H=powers(f,N)
    complex_data=np.iscomplexobj(f)
    rng=np.random.default_rng(1960)
    def vals(B,k,Q=None):
        n=B.shape[0]
        def project(v):
            return v if Q is None else v-Q@(Q.conj().T@v)
        BT=B.conj().T
        def y(v):return project(B@(BT@project(v)))
        if n<=160:
            e=eigh(y(np.eye(n)),subset_by_index=[n-k,n-1],eigvals_only=True)
        else:
            op=LinearOperator((n,n),matvec=y,dtype=B.dtype)
            v=rng.normal(size=n)
            if complex_data:v=v+1j*rng.normal(size=n)
            e=eigsh(op,k+4,which='LA',v0=v,return_eigenvectors=False,tol=2.e-12,ncv=min(n,3*k+22))
        return 1/np.sort(e)[::-1][:k]
    # Zero columns at the end in the polynomial truncation cannot impose a constraint.
    J=np.linalg.norm(H,axis=0)>0
    H=H[:,J]
    if H.size:
        Q,s,_=np.linalg.svd(H,full_matrices=False)
        Q=Q[:,s>1.e-12*s[0]]
    else:Q=None
    # Nonzero eigenvalues of W^* W and W W^* agree.
    return vals(W.T.conj().tocsc(),k+1),vals(Wb,k,Q)
def params(f):
    return [[int(i),float(c.real),float(c.imag)] for i,c in enumerate(f) if abs(c)>1.e-16]
def reconstruct(params):
    f=np.zeros(max(i for i,_,_ in params)+1,complex)
    for i,x,y in params:f[i]=x+1j*y
    if not np.any(f.imag):return f.real
    return f

def posderivative(f):
    """Sufficient certified-in-form criterion for injectivity, positive real derivative."""
    if f[0].real>np.sum(np.abs(f[1:]))+1.e-12:return True
    t=2*pi*np.arange(4096)/4096
    a=np.polynomial.polynomial.polyval(np.exp(1j*t),f).real
    return np.min(a)>(pi/4096)*np.sum(np.arange(len(f))*np.abs(f))+1.e-10

def testcase(f,N,k,kind):
    D,B=solve(f,N,k)
    return row(kind,2,'polynomial conformal Ritz',dict(N=N,f=params(f),positive_real_derivative=bool(posderivative(f))),D,B,k)

def family():
    yield 'disk',np.ones(1)
    for i in (1,2,3,4,5,6,8):
        for a in (.05,.15,.25,.45,.65,.8,.95):
            f=np.zeros(i+1);f[0]=1;f[i]=a
            yield 'ruffled disk',f
    for r in (.3,.5,.65,.75,.825,.9,.95,.985):
        for l in (2,3,4):
            # F(z)=z + sum 2 r^j z^(jl+1)/(jl+1) with Fejer averaging.
            # Re f>0 for r<1: convolution of the positive Poisson kernel with Fejer.
            j=np.arange(9)
            f=np.zeros(8*l+1);f[j*l]=2*r**j*(1-j/9);f[0]=1.
            yield 'Fejer disk',f
    rng=np.random.default_rng(1955)
    for _ in range(80):
        f=rng.normal(size=7)+1j*rng.normal(size=7)
        f[1:]*=np.arange(1,7.)**(-.5)
        f[0]=0.
        v=np.polynomial.polynomial.polyval(np.exp(2j*pi*np.arange(4096)/4096),f)
        f*=rng.uniform(.3,.93)/(-np.min(v.real))
        f[0]=1.
        assert posderivative(f)
        yield 'asymmetric disk',f
if __name__=='__main__':
    N=int(sys.argv[1]);k=int(sys.argv[2])
    with (OUT/f'conformal_{N}.jsonl').open('w') as out:
        for name,f in family():
            result=testcase(f,N,k,name)
            save(result,out)
            print(name,N,result['params']['positive_real_derivative'],round(result['ratio2'],8),round(result['min_even_ratio'],8),result['argmin_even'],flush=True)
