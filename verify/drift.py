"""Necessary pencil in two dimensions. Diagnostic finite sections only.

T = d_x + i d_y, b = Lap^2 - t Dir, K_ab = q(u_a, T u_b).
For a strict violation, sqrt(t) b^{-1} K has k eigenvalues outside
the unit circle and their invariant subspace is strictly b-negative.
This script tests roots separately from the ordinary spectral archive.
"""
from spectra import np,pi,save
from conformal import base,loc,count
from pathlib import Path
from scipy import sparse as sp
from scipy.linalg import eigvals,eigh,solve,null_space,schur
import sys
OUT=Path(__file__).resolve().parent/'diagnostics'

def cosine(n,l):
    # cos(j pi x/l)-cos((j+2)pi x/l), j=0,...,n-1
    k=np.arange(n+2)
    f=k*pi/l
    R=(np.eye(n+2)-np.eye(n+2,k=-2))[:,:n]
    mass=np.full(n+2,l/2);mass[0]=l
    M,G,B=[R.T@((mass*f**p)[:,None]*R) for p in (0,2,4)]
    # Integral cos(a) times d cos(b).
    a=k[:,None];b=k[None,:]
    ok=(a+b)%2==1
    C=np.where(ok,2*b*b/np.where(ok,a*a-b*b,1),0.)
    J=R.T@C@R
    P=R.T@((f*f)[:,None]*C)@R
    for H in J,P:assert np.linalg.norm(H+H.T)<1e-10*max(np.linalg.norm(H),1)
    return M,G,B,J,P

def rect(n,l=None):
    x=cosine(n,pi)
    if l is None:
        return x[2],x[1],x[4],x[3]
    M,G,B,J,P=x
    m,g,b,j,p=cosine(n,l*pi)
    kron=np.kron
    return (kron(B,m)+kron(M,b)+2*kron(G,g),kron(G,m)+kron(M,g),
            kron(P,m)+kron(J,g)+1j*(kron(M,p)+kron(G,j)),
            kron(J,m)+1j*kron(M,j))

def disk(n,P,Q):
    # g = |P|^2 v = -Delta u in parameter disk, v a Zernike polynomial.
    # Keep precisely the v that give g perpendicular to both harmonic axes.
    # A square (p,q)-box preserves compressed analytic multiplication.
    d=len(P)-1
    m=n+2*d
    size=max(m+2,n+d+len(Q)-1)+1
    r=size**2
    a=np.arange(r)
    i=a//size; j=a%size; s=i+j
    up=i+1<size; down=j>0
    Z=sp.csc_matrix((np.r_[(i[up]+1)/np.sqrt((s[up]+1)*(s[up]+2)),j[down]/np.sqrt(s[down]*(s[down]+1))],
                    (np.r_[a[up]+size,a[down]-1],np.r_[a[up],a[down]])),shape=(r,r))
    def mul(f):
        Id=sp.eye(r,format='csc')
        C=f[-1]*Id
        for x in f[-2::-1]:
            C=Z@C+x*Id
        return C
    Pz,Qz=mul(P),mul(Q)
    def em(N):
        _,_,p,q=base(N)
        return sp.csc_matrix((np.ones(len(p)),(p*size+q,np.arange(len(p)))),shape=(r,len(p)))
    V=em(n)
    G=Pz.conj().T@(Pz@V)
    H=G[((i==0)|(j==0))&(s<=m),:].toarray()
    nonempty=np.linalg.norm(H,axis=1)>0
    H=H[nonempty,:]
    H/=np.linalg.norm(H,axis=1)[:,None]
    L=null_space(H,rcond=1e-11)
    _,C,p,q=base(m)
    U1=C.conj().T@(em(m+2).T@G)
    U=em(m+2)@C@U1
    TU=-em(m+1)[:,loc(p+1,q)]@U1
    # F' = P/Q, multiply T u by F' without truncation error in needed modes.
    W=sp.linalg.splu(Qz.tocsc()).solve((Pz@TU).toarray())
    def gram(M):
        return (M.conj().T@M).toarray()
    A=gram(Qz@Pz@V)
    M=gram(U1)
    K0=((Pz.conj().T@Qz@V).conj().T@TU).toarray()
    K1=U.conj().T@W
    return tuple(L.conj().T@A0@L for A0 in (A,M,K0,K1))

def evalform(AB,t):
    A,M,K0,K1=AB
    b=A-t*M
    K=(K0-t*K1)*t**.5
    # Leading root moduli, and b inertia on the exterior Schur subspace.
    C=solve(b,K,assume_a='her')
    S,U,n=schur(C,output='complex',sort=lambda z:abs(z)>1+1e-6)
    e=np.diag(S)
    pos=np.argsort(-np.abs(e))
    R=U[:,:n]
    V=R.conj().T@b@R
    V=(V+V.conj().T)*.5
    v=np.linalg.eigvalsh(V)
    scale=np.linalg.norm(K0)+np.linalg.norm(K1)*t
    return dict(t=t,out=int(n),bneg=int((v<0).sum()),bpos=int((v>0).sum()),
              trace=float(abs(e.sum())/max(1.,abs(e).max())),root=[[float(z.real),float(z.imag)] for z in e[pos[:6]]])

def report(kind,param,AB,D,f,unit=False):
    B=eigh(AB[0],AB[1],eigvals_only=True,subset_by_index=[0,4])
    cap=D[2]
    low=max(D[1],B[0])
    tests=[('middle',(low+cap)/2),('high',.98*cap+.02*low)] if low<cap-1.e-7 else [('high',.99*cap+.01*D[1])]
    if unit:tests=[('middle',8.55),('low',7.),('next',23.)]
    for name,t in tests:
        out=evalform(AB,t)
        out.update(kind=kind,param=param,cut=name,D=D[:5].tolist(),B=B.tolist(),size=int(AB[0].shape[0]))
        save(out,f)
        print(kind,param,name,'B/D',*(round(x,6) for x in [B[0],B[1],cap]),'count',out['out'],out['bneg'],'z',*(round(abs(complex(*z)),6) for z in out['root'][::2]),flush=True)

if __name__=='__main__':
    from rational_lobes import rational
    n=int(sys.argv[1])
    with (OUT/f'drift_{n}.jsonl').open('w') as f:
        report('interval',0,rect(n*4),np.arange(1.,7.)**2,f,True)
        for l in (1.2,1.35,1.5,1.6,1.75,2.,3.):
            x=np.arange(1.,8.)**2
            report('rectangle',l,rect(n,l),np.sort((x[:,None]+x/l**2).ravel()),f)
        for a in (.05,.15,.35,.55,.75):
            P=np.array([1.,0.,a]); Q=np.ones(1)
            D,_=rational(P,Q,32,6)
            report('ruffle',a,disk(n,P,Q),D,f)
        for a in (.1,.2,.25,.3,.4,.5,.6,.7):
            P=np.array([1.,0.,a]); Q=np.array([1.,0.,-2*a,0.,a*a])
            D,_=rational(P,Q,48,6)
            report('lobes',a,disk(n,P,Q),D,f)
