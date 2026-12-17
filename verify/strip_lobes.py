"""A separate Ritz solver for the rational dumbbells.

Map the infinite strip |Im v|<pi/2, z=tanh(v/2), by
    2 (1-c) F(z) = 2 [sinh v + b (cosh v - 1)] / [M + cosh v],
    M=(1+c)/(1-c).
Use finite s=Re v cutoffs, and Legendre spectral elements continuous for
Dirichlet, C^1 for buckling. Values are unscaled to agree with rational_lobes.py.
The two reflection parities in Im v are split for every b. At b=0
we also split the reflection in s. Numerical quadrature, no certification.
"""
from spectra import np,pi,leggauss,Legendre,OUT,row,save
from functools import lru_cache
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
import sys, time

@lru_cache(64)
def line(p,r,q):
    x,w=leggauss(q)
    if r==1:
        boundary=[Legendre([.5,-.5]),Legendre([.5,.5])]
    else:
        t=Legendre([.5,.5])
        boundary=[1-3*t*t+2*t**3,2*t*(1-t)**2,3*t*t-2*t**3,2*(t-1)*t*t]
    bubbles=[Legendre.basis(j).integ(r,lbnd=-1) for j in range(r,p+1-r)]
    P=boundary+bubbles
    assert len(P)==p+1
    return x,w,tuple(np.column_stack([f.deriv(i)(x) for f in P]) for i in range(r+1))

def interval(a,b,p,r,q):
    x,w,Z=line(p,r,q)
    h=(b-a)/2
    scale=np.ones(p+1)
    if r==2:scale[[1,3]]=h
    return (b+a)*.5+h*x,h*w,[U*scale/h**j for j,U in enumerate(Z)]

def map2(s,t,M,b):
    v=s[:,None]+1j*t[None,:]
    f=2*(1+M*np.cosh(v)+b*(M+1)*np.sinh(v))/(M+np.cosh(v))**2
    return f.real**2+f.imag**2

def elem(smesh,tmesh,p,R,M,b,r,q):
    """Assemble tensor element forms for one fixed pair of symmetries."""
    ns,nt=len(smesh)-1,len(tmesh)-1
    count=p+1-r
    # Indices of y and derivative at each vertex are shared; others are interior.
    def ids(i,n):
        left=np.arange(r)+i*r
        return np.r_[left,left+r,(n+1)*r+(count-r)*i+np.arange(count-r)]
    def idset(n,par):
        keep=np.ones(n*count+r,dtype=bool)
        keep[n*r:(n+1)*r]=False
        if par!=0:
            if par==-1:keep[0]=False
            if par==1 and r==2:keep[1]=False
        else:keep[:r]=False
        return keep
    ks=idset(ns,R[0]); kt=idset(nt,R[1])
    m=ks.sum()*kt.sum()
    W=np.outer(ks,kt)
    G=np.full(W.shape,-1,dtype=np.int32)
    G[W]=np.arange(m)
    ii=[];jj=[];aa=[];mm=[]
    for i,(a,b1) in enumerate(zip(smesh[:-1],smesh[1:])):
        s,ws,S=interval(a,b1,p,r,q)
        for j,(c,d) in enumerate(zip(tmesh[:-1],tmesh[1:])):
            t,wt,T=interval(c,d,p,r,q)
            idx=G[np.ix_(ids(i,ns),ids(j,nt))].ravel()
            ok=idx>=0
            ix=idx[ok]; k=len(ix)
            def gram(A,w):return A.T@(w[:,None]*A)
            energy=np.kron(gram(S[1],ws),gram(T[0],wt))+np.kron(gram(S[0],ws),gram(T[1],wt))
            energy=energy[np.ix_(ok,ok)]
            J=map2(s,t,M,b)
            w=ws[:,None]*wt[None,:]
            if r==1:
                V=np.kron(S[0],T[0])[:,ok]
                A=energy
                B=gram(V,(w*J).ravel())
            else:
                V=(np.kron(S[0],T[2])+np.kron(S[2],T[0]))[:,ok]
                A=gram(V,(w/J).ravel())
                B=energy
            ii.append(np.repeat(ix,k));jj.append(np.tile(ix,k))
            aa.append(A.ravel());mm.append(B.ravel())
    ind=np.concatenate(ii),np.concatenate(jj)
    def mat(a):
        F=sp.csc_matrix((np.concatenate(a),ind),shape=(m,m))
        return (F+F.T)*.5
    A=mat(aa);B=mat(mm)
    Z=sp.diags(A.diagonal()**(-.5),format='csc')
    A=Z@A@Z; B=Z@B@Z
    return A.tocsc(),B.tocsc()

def mesh(M,tail,maxh,nt):
    L=np.log(2*M)
    edges=np.r_[0.,min(.5,L/2),L,L+tail]
    s=np.array([0.])
    for a,b in zip(edges,edges[1:]):
        s=np.r_[s,np.linspace(a,b,int(np.ceil((b-a)/maxh))+1)[1:]]
    t=np.linspace(0,pi/2,nt+1)
    return s,t

def strip(c,b,k=8,p=8,q=None,tail=13.,maxh=1.6,nt=2,verbose=False):
    if q is None:q=p+10
    assert abs(2*b)<1+c and 0<=c<1
    M=(1+c)/(1-c)
    s,t=mesh(M,tail,maxh,nt)
    if b!=0.:s=np.r_[-s[:0:-1],s]
    rng=np.random.default_rng(239)
    out=[]
    for r in (1,2):
        vals=[]
        for a1 in ((-1,1) if b==0. else (0,)):
            for a2 in (-1,1):
                A,B=elem(s,t,p,(a1,a2),M,b,r,q)
                n=A.shape[0]
                lam=eigsh(A,k=k+2,M=B,sigma=0.,which='LM',return_eigenvectors=False,
                          ncv=max(28,3*k+2),tol=1e-12,v0=rng.normal(size=n))*(2*(1-c))**2
                vals.extend(lam)
                if verbose:print('  ',r,a1,a2,n,np.sort(lam)[:4],flush=True)
        out.append(np.sort(vals)[:k+2-r])
    return out

def main():
    p=int(sys.argv[1])
    maxh=float(sys.argv[2]);nt=int(sys.argv[3]);tail=float(sys.argv[4]);k=8
    pairs=[(.95,0.),(.95,.005),(.925,0.),(.9,0.),(.875,0.),(.85,0.),(.97,0.),(.98,0.),(.99,0.),(.995,0.),(.999,0.),(0.,0.)]
    if len(sys.argv)>5:pairs=[tuple(map(float,a.split(','))) for a in sys.argv[5:]]
    with (OUT/f'strip_{p}_{maxh}_{nt}_{tail}.jsonl').open('w') as fp:
        for c,b in pairs:
            start=time.perf_counter()
            D,B=strip(c,b,k,p,p+10,tail,maxh,nt)
            result=row('strip dumbbell',2,'strip spectral elements',dict(b=b,c=c,p=p,q=p+10,maxh=maxh,nt=nt,tail=tail),D,B,k)
            save(result,fp)
            print('p',p,'pair',c,b,'time',round(time.perf_counter()-start,3),'D3/B2',D[2],B[1],'ratios',*(round(float(x),10) for x in B[1::2]/D[2::2]),flush=True)
if __name__=='__main__':main()
