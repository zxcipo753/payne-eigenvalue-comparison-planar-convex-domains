"""Solid of revolution via conformal strip spectral elements in the meridian.

An axisymmetric domain in R^d has angular factors on S^{d-2}. Write a
degree-l mode as r^j v(X,r) Y_l with j=min(2,l). The radial measure for v
becomes r^p, p=d-2+2j, and the scalar differential expression becomes the plane
Laplacian plus p/r times the radial derivative, minus (l-j)(l+j+d-3)/r^2. The resulting strip
forms require no evaluation on the rotation axis. This numerical exploration
of the quotients in main.tex (1.1) is not a certificate.
"""
from spectra import np,OUT,pi,save,row,harmonic_mult,ball
from strip_lobes import interval,mesh
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
import sys,time

def geometry(v,c,b,series):
    # H=2(1-c) (z+b z^2)/(1-c z^2); optional real polynomial in H.
    M=(1+c)/(1-c)
    H=2*(np.sinh(v)+b*(np.cosh(v)-1))/(M+np.cosh(v))
    dH=2*(1+M*np.cosh(v)+b*(M+1)*np.sinh(v))/(M+np.cosh(v))**2
    # w = H + a2 H^2 + ... . If sum j |aj| max|H|^(j-1)<1 then injective.
    F=H.copy()
    df=np.ones_like(H)
    for j,a in enumerate(series,2):
        if a:
            F+=a*H**j
            df+=a*j*H**(j-1)
    return F,dH*df

def grid(c,b,series,p,nt,maxh,tail):
    M=(1+c)/(1-c)
    s,t=mesh(M,tail,maxh,nt)
    sym=b==0 and not any(series[0::2])
    if not sym:s=np.r_[-s[:0:-1],s]
    return s,t,sym

def tables(c,b,series,p,q,nt,maxh,tail,order):
    s,t,sym=grid(c,b,series,p,nt,maxh,tail)
    ns,nt=len(s)-1,len(t)-1
    diff=p+1-order
    def ids(i,n):
        first=i*order+np.arange(order)
        return np.r_[first,first+order,(n+1)*order+(diff-order)*i+np.arange(diff-order)]
    nx,ny=ns*diff+order,nt*diff+order
    G=np.arange(nx*ny).reshape(nx,ny)
    def keep(n,a):
        ok=np.ones(n*diff+order,dtype=bool)
        ok[n*order:(n+1)*order]=False
        if a==0:ok[:order]=False
        elif a==-1:ok[0]=False
        elif order==2:ok[1]=False
        return ok
    sectors={a:np.flatnonzero(np.outer(keep(ns,a),keep(nt,1))) for a in ([-1,1] if sym else [0])}
    S=[interval(a,b1,p,order,q) for a,b1 in zip(s,s[1:])]
    T=[interval(a,b1,p,order,q) for a,b1 in zip(t,t[1:])]
    # Collapse the precomputed list into one table of shape (nelem,nquad,ndof).
    data=[]
    for i,(x,wx,X) in enumerate(S):
        for j,(y,wy,Y) in enumerate(T):
            idx=G[np.ix_(ids(i,ns),ids(j,nt))].ravel()
            v=(x[:,None]+1j*y[None,:]).ravel()
            F,f=geometry(v,c,b,series)
            r=F.imag;J=np.abs(f)**2
            assert np.min(r)>0 and np.min(J)>0
            V=np.kron(X[0],Y[0]);Ds=np.kron(X[1],Y[0]);Dt=np.kron(X[0],Y[1])
            if order==2:
                Lap=np.kron(X[2],Y[0])+np.kron(X[0],Y[2])
                Dr=(Ds*f.imag[:,None]+Dt*f.real[:,None])/r[:,None]
            else:Lap=Dr=None
            data.append((idx,r,J,np.outer(wx,wy).ravel(),V,Ds,Dt,Lap,Dr))
    return data,sectors,nx*ny

def scalar(tables,power,order,num,check=False,potential=0):
    data,sectors,N=tables
    ii=[];jj=[];aa=[];bb=[]
    for idx,r,J,w,V,Ds,Dt,Lap,Dr in data:
        W=w*r**power
        def gram(X,W):return X.T@(W[:,None]*X)
        E=gram(Ds,W)+gram(Dt,W)
        if potential:E+=potential*gram(V,W*J/(r*r))
        if order==1:A=E;B=gram(V,W*J)
        else:A=gram(Lap+power*Dr-potential*J[:,None]*V/r[:,None]**2,W/J);B=E
        aa.append(A.ravel());bb.append(B.ravel())
        ii.append(np.repeat(idx,len(idx)));jj.append(np.tile(idx,len(idx)))
    I=np.concatenate(ii),np.concatenate(jj)
    def assemble(a):
        A=sp.csc_matrix((np.concatenate(a),I),shape=(N,N))
        return ((A+A.T)*.5).tocsc()
    A=assemble(aa);B=assemble(bb)
    vals=[]
    for a,idx in sectors.items():
        C=A[idx,:][:,idx].tocsc()
        D=B[idx,:][:,idx].tocsc()
        T=sp.diags(C.diagonal()**(-.5),format='csc')
        C=(T@C@T).tocsc();D=(T@D@T).tocsc()
        rng=np.random.default_rng(2610)
        m=min(len(idx)-2,num)
        v,Y=eigsh(C,k=m,M=D,sigma=0.,which='LM',v0=rng.normal(size=len(idx)),
                   ncv=max(21,3*m),tol=3.e-11)
        if check:
            eps=np.linalg.norm(C@Y-(D@Y)*v,axis=0)/np.linalg.norm(C@Y,axis=0)
            assert max(eps)<5.e-6,max(eps)
        vals.extend((float(x),int(a)) for x in v)
    return sorted(vals)[:num]

def solve(d,c,b=0.,series=(),k=8,p=6,q=None,tail=10.,maxh=2.,nt=1,lmax=5,check=True):
    assert d>=3 and c>=0 and c<1. and abs(2*b)<1+c
    assert sum(j*abs(a)*(2*(1+abs(b)))**(j-1) for j,a in enumerate(series,2))<1
    q=q or p+8
    out=[]
    for order in (1,2):
        tab=tables(c,b,series,p,q,nt,maxh,tail,order)
        vals=[]
        for ell in range(lmax+1):
            m=harmonic_mult(d-1,ell)
            degree=min(2,ell)
            a=scalar(tab,d-2+2*degree,order,2+(k+2)//m,check,(ell-degree)*(ell+degree+d-3))
            for (x,par) in a:vals.extend([(x,ell,par)]*min(m,k+1))
            vals.sort()
            del vals[k+2-order:]
            # Check all degrees through lmax, without assuming monotonicity for buckling.
        out.append(vals)
    assert all(len(v)>=k+2-order and v[-1][0]>0 for order,v in enumerate(out,1))
    par=dict(c=c,b=b,series=list(series),p=p,q=q,maxh=maxh,nt=nt,tail=tail,lmax=lmax,
             sectors=[[(l,par) for val,l,par in A] for A in out])
    return row('solid of revolution',d,'meridian spectral elements',par,*[[v for v,l,par in A] for A in out],k)

def cases():
    for c in (0.,.15,.25,.35,.45,.55,.65,.75,.8,.85,.9,.95,.98):
        yield c,0.,()
    for c in (.4,.65,.85,.95):
        for b in (.007,.045,.15):
            yield c,b,()
    for c in (0.,.35,.65,.85):
        for a in (-.06,-.03,.03,.06):
            yield c,0.,(0.,a)
    for a in (-.12,-.05,.05,.12):
        yield 0.,0.,(a,-.024,.002)
    # Fifth-/seventh-order perturbations without lower-order components.
    for degree in (4,5,6,7):
        for a in (-.8,.8):
            yield 0.,0.,(0.,)*(degree-2)+(a/(degree*2**(degree-1)),)
def main():
    d,p,nt=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    with (OUT/f'axial_{d}_{p}_{nt}.jsonl').open('w') as fp:
        for c,b,ser in cases():
            start=time.perf_counter()
            r=solve(d,c,b,ser,p=p,nt=nt,q=p+10,tail=12,maxh=1.7,k=10,lmax=5)
            save(r,fp)
            print(d,p,c,b,ser,'time',round(time.perf_counter()-start,2),'even',*(round(x,8) for x in np.array(r['B'][1::2])/r['D'][2::2]),flush=True)
if __name__=='__main__':main()
