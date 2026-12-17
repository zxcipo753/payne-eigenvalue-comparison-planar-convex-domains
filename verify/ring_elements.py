"""Adaptive periodic-annulus tensor elements, independent of ring.py.

Direct conformal weights, one or two reflection axes, geometric mesh near
the poles. Dirichlet values use C0 functions. Buckling uses C1 functions
and the Laplacian directly, without harmonic moment constraints.
"""
from spectra import np,pi,OUT,row,save,shell
from strip_lobes import interval
from scipy.sparse import csc_matrix,diags
from scipy.sparse.linalg import eigsh
import sys,time

def points(L,h,ratio):
    x=[0.]
    # The natural corner scale is h. Grow with distance from the pole.
    while x[-1]+(h+x[-1])*(ratio-1)*1.32 < L:
        x.append(x[-1]+(h+x[-1])*(ratio-1))
    x.append(L)
    if len(x)==2:x.insert(1,L/2)
    return np.array(x)

def weights(s,t,c,b):
    z=np.exp(-s[:,None]+1j*t)
    w=z*(1+2*b*z+c*z*z)/(1-c*z*z)**2
    return abs(w)**2

def spectrum(sm,tm,par,n,r,Q,c,b,k):
    h=n+1-r
    ns,nt=len(sm)-1,len(tm)-1
    def idx(i,nsub):
        return np.r_[i*r+np.arange(2*r),(nsub+1)*r+i*(h-r)+np.arange(h-r)]
    def axis(nsub,a,z):
        t=np.ones(nsub*h+r,dtype=bool)
        for i,p in ((0,a),(nsub*r,z)):
            if p==0:t[i:i+r]=False
            elif p==-1:t[i]=False
            elif r==2:t[i+1]=False
        return t
    M=np.outer(axis(ns,0,0),axis(nt,*par))
    g=np.full(M.shape,-1,dtype=np.int32)
    g[M]=np.arange(M.sum())
    S=[interval(a,b1,n,r,Q) for a,b1 in zip(sm,sm[1:])]
    T=[interval(a,b1,n,r,Q) for a,b1 in zip(tm,tm[1:])]
    I=[];J=[];W=[];E=[]
    for i,(s,ws,U) in enumerate(S):
        for j,(t,wt,V) in enumerate(T):
            loc=g[np.ix_(idx(i,ns),idx(j,nt))].ravel()
            ok=loc>=0
            loc=loc[ok]
            def gr(a,b):return a.T@(b[:,None]*a)
            K=np.kron(gr(U[1],ws),gr(V[0],wt))+np.kron(gr(U[0],ws),gr(V[1],wt))
            H=weights(s,t,c,b)
            w=np.outer(ws,wt)
            if r==1:
                L=np.kron(U[0],V[0])[:,ok]
                A=gr(L,(w*H).ravel())
            else:
                L=(np.kron(U[0],V[2])+np.kron(U[2],V[0]))[:,ok]
                A=gr(L,(w/H).ravel())
            I.append(np.repeat(loc,len(loc)));J.append(np.tile(loc,len(loc)))
            W.append(A.ravel());E.append(K[np.ix_(ok,ok)].ravel())
    n=M.sum()
    ij=np.concatenate(I),np.concatenate(J)
    def mat(X):
        m=csc_matrix((np.concatenate(X),ij),shape=(n,n))
        return ((m+m.T)*.5).tocsc()
    A,B=map(mat,(E,W) if r==1 else (W,E))
    D=diags(1/np.sqrt(A.diagonal()))
    A=(D@A@D).tocsc(); B=(D@B@D).tocsc()
    u=eigsh(A,k+2,M=B,sigma=0.,which='LM',tol=1e-11,return_eigenvectors=False,
            ncv=max(24,3*k+5),v0=np.random.default_rng(444).normal(size=n))
    return np.sort(u)

def ring(q,c,b,n=8,ratio=2.,k=8):
    assert abs(2*b)<1+c and 0<=c<1 and 0<q<1
    h=max(.001,min(.7,(-np.log(c)/2 if c else 1)))
    Sm=points(-np.log(q),h,ratio)
    Tm=points(pi/2,h,ratio)
    if b:Tm=np.r_[Tm,pi-Tm[-2::-1]]
    P=[(a,s) for a in (-1,1) for s in (-1,1) if not b or a==s]
    sol=[]
    for r in (1,2):
        v=[spectrum(Sm,Tm,p,n,r,n+10,c,b,k) for p in P]
        sol.append(np.sort(np.concatenate(v))[:k+2-r])
    return row('two channels',2,'annular spectral elements',dict(q=q,c=c,b=b,n=n,ratio=ratio,ns=len(Sm)-1,nt=len(Tm)-1),*sol,k)

def main(n,ratio):
    test=[(.35,0.,0.),(.3,.75,0.),(.3,.92,0.),(.3,.95,0.),(.3,.95,.008),
          (.3,.98,0.),(.55,.98,0.),(.3,.98,.008),(.55,.98,.008)]
    with (OUT/f'ring_hp_{n}_{ratio}.jsonl').open('w') as f:
        for q,c,b in test:
            t=time.time()
            res=ring(q,c,b,n,ratio)
            save(res,f)
            if c==0:
                D,B=shell(2,q,8,34)
                print('control',max(abs(res['D']/D-1)),max(abs(res['B']/B-1)))
            print(n,q,c,b,res['params']['ns'],res['params']['nt'],round(time.time()-t,2),
                  res['ratio2'],res['B'][3]/res['D'][4],res['min_even_ratio'],flush=True)
if __name__=='__main__':main(int(sys.argv[1]),float(sys.argv[2]))
