"""Independent Fourier and Legendre annular spectral screen.

For an analytic injection F with rational derivative P/Q on q<|z|<1 use
z=exp(s+i theta) and a periodic rectangular strip. Each trial pencil is
sparse in angular frequency. Two distinct maps include eccentric circular
holes and the two channels of a pierced dumbbell. Floating point only.
"""
from spectra import np, OUT, row, save, basis, shell
from numpy.polynomial.legendre import legvander
from scipy.linalg import cholesky,solve_triangular
from scipy.sparse import bmat,bsr_matrix,diags
from scipy.sparse.linalg import splu,eigsh,LinearOperator
from collections import defaultdict
import sys,time

def blocked(mm,nr,nc,k,m):
    idx=sorted(mm.keys())
    counts=np.bincount([i for i,j in idx],minlength=nr)
    return bsr_matrix((np.array([mm[p] for p in idx]),np.array([j for i,j in idx]),np.r_[0,np.cumsum(counts)]),shape=(nr*k,nc*m)).tocsc()

def values(A,B,k,H=None):
    # Returns Ritz eigenvalues of (A,B) on ker H* using an energy saddle solve.
    A=((A+A.T)*.5).tocsc()
    B=((B+B.T)*.5).tocsc()
    d=diags(1/np.sqrt(A.diagonal()))
    A=(d@A@d).tocsc(); B=(d@B@d).tocsc()
    if H is None:
        f=splu(A)
        op=LinearOperator(A.shape,matvec=f.solve,dtype=float)
    else:
        H=d@H
        H=H@diags(1/np.sqrt(np.asarray(H.power(2).sum(axis=0)).ravel()))
        n=A.shape[0]
        f=splu(bmat([[A,H],[H.T,None]],format='csc'))
        def solve(v):
            return f.solve(np.r_[v,np.zeros(H.shape[1])])[:n]
        op=LinearOperator(A.shape,matvec=solve,dtype=float)
    rng=np.random.default_rng(172)
    mu=eigsh(A,k+4,M=B,sigma=0.,OPinv=op,which='LM',ncv=3*k+16,tol=2.e-12,return_eigenvectors=False,v0=rng.normal(size=A.shape[0]))
    return np.sort(mu)[:k]

def solve(q,P,Q,m=26,n=20,k=12):
    assert 0<q<1
    L=-np.log(q)
    N=2*m+1
    M=n+10
    degrees=range(-m,m+1)
    # Dirichlet, source, and dual Poisson bases. Integrate exponential
    # moments sufficiently accurately even for the high harmonic constraints.
    num=max(2*M+12, int(3*np.sqrt(L*(m+max(P)-min(P)+12)))+M+16)
    x,w,(U,dU)=basis(n,1,num)
    _,_,(R,dR)=basis(M,1,num)
    s=(x-1)*L/2
    w=w*L/2
    dU=dU*(2/L)
    dR=dR*(2/L)
    V=legvander(x,n-1)
    def gram(A,B,expo):
        return A.T@((w*np.exp(s*expo))[:,None]*B)
    def shifts(F):
        for i,a in F.items():
            if a:
                for j,b in F.items():
                    if b:yield i,j,a*b
    A0=defaultdict(float)
    A1=defaultdict(float)
    B0=defaultdict(float)
    # Dirichlet trial Q*U. Gradient is Q*(partial_s+i partial_theta) U.
    # Buckling source bar(P)*v; numerator is norm of Q*v/r.
    for i,j,c in shifts(Q):
        a=gram(dU,dU,i+j)
        b=gram(dU,U,i+j)
        h=gram(U,U,i+j)
        t=c*gram(V,V,i+j-2)
        for l in degrees:
            p=l+i-j
            if abs(p)>m:continue
            key=l+m,p+m
            A0[key]+=c*(a-p*b-l*b.T+l*p*h)
            A1[key]+=t
    for i,j,c in shifts(P):
        a=c*gram(U,U,i+j+2)
        for l in degrees:
            p=l+i-j
            if abs(p)<=m:B0[l+m,p+m]+=a
    D=values(blocked(A0,N,N,n,n),blocked(B0,N,N,n,n),k+1)
    # Build dual Poisson mass norm. For each output Fourier degree h the
    # only source columns have input degree h+j, j in supp(P).
    A=gram(dR,dR,0); B=gram(R,R,0)
    g={i:v*gram(R,V,i) for i,v in P.items() if v}
    W={}
    H={}
    j0=0
    for h in range(-m-max(g),m-min(g)+1):
        where=[j for j in g if abs(h+j)<=m]
        if not where:continue
        # P times the holomorphic subspace is the whole holomorphic
        # subspace. Impose its Laurent monomials directly, avoiding exact
        # dependencies at the edges of the angular truncation.
        anti=np.exp(-h*(s+L) if h>0 else -h*s) if h else x
        for j in where:
            wj=np.exp(j*s)*w*P[j]
            H[h+j+m,j0]=(V.T@(wj*anti))[:,None]
        Lh=cholesky(A+h*h*B,lower=True,check_finite=False)
        Z=solve_triangular(Lh,np.hstack([g[j] for j in where]),lower=True,check_finite=False)
        for d,j in enumerate(where):
            W[j0,h+j+m]=Z[:,d*n:(d+1)*n]
        j0+=1
    W=blocked(W,j0,N,M,n)
    Atest={(j+m,j+m):(V.T@(w*np.exp(j*s if j>=0 else j*(s+L))))[:,None] for j in degrees}
    from scipy.sparse import hstack
    H=hstack([blocked(Atest,N,N,n,1),blocked(H,N,j0,n,1)],format='csc')
    Buck=values(blocked(A1,N,N,n,n),W.T@W,k,H)
    return D,Buck

def family():
    for q in (.12,.35,.65,.86):
        yield 'ring',q,0.,0.
        for a in (.25,.55,.75,.88):
            yield 'eccentric holes',q,a,0.
    for c in (.2,.4,.55,.65,.75,.82,.88,.92,.95,.98):
        for q in (.035,.12,.3,.55,.75):
            for b in (0.,.008,.12):
                yield 'two channels',q,c,b
    for q in (.08,.2,.45,.72):
        for c in (.4,.8,.98,.999):
            yield 'confocal ellipses',q,c,0.
    for k in (3,4,6):
        for a in (.6,.95):
            for q in (.15,.45,.75):yield 'corrugated hole',q,a,k

def ring(kind,q,c,b,m,n,k=12):
    P,Q={0:1.},{0:1.}
    if kind=='eccentric holes':
        P={0:1-c*c}
        Q={0:1.,1:-2*c,2:c*c}
    elif kind=='two channels':
        P={0:1.,1:2*b,2:c}
        Q={0:1.,2:-2*c,4:c*c}
    elif kind=='confocal ellipses':
        P[-2]=-c*q*q
    elif kind=='corrugated hole':
        P[-b]=-c*q**b
    D,B=solve(q,P,Q,m,n,k)
    return row(kind,2,'annular Fourier and Legendre',dict(q=q,c=c,b=b,m=m,n=n),D,B,k)

def run(m,n,start=0,stop=None):
    path=OUT/f'ring_{m}_{n}.jsonl'
    t=time.time()
    with path.open('w') as fp:
        for i,prm in enumerate(list(family())[start:stop]):
            d=ring(*prm,m,n)
            if prm[0]=='ring':
                D,B=shell(2,prm[1],12,n=36)
                print('radial control',prm[1],np.max(abs(1-d['D']/D)),np.max(abs(1-d['B']/B)))
            if i%10==0 or d['min_even_ratio']<1:
                print(i,round(time.time()-t,2),prm,round(d['ratio2'],6),round(d['min_even_ratio'],6),d['argmin_even'],flush=True)
            save(d,fp)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
