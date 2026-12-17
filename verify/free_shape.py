"""Unconstrained complex logarithmic deformations of a full meridian strip.

Search only. The boundary segment screen detects some failures of injectivity,
and passing it does not certify univalence. Spectra are conforming approximations
on truncated parameter strips, subject to quadrature and rounding errors.
"""
from spectra import np,pi,row,save
from strip_lobes import mesh,interval,map2
from optimize_neck import Elements,Problem,score
from scipy.sparse.linalg import splu,LinearOperator
from scipy.optimize import minimize
from scipy.special import logsumexp
from pathlib import Path
import time,sys,json
OUT=Path(__file__).resolve().parent/'diagnostics'

def features(v,c,deg):
    """Real and imaginary parts of full complex coefficients, with no parity."""
    L=np.log(2*(1+c)/(1-c))
    cols=[np.tanh(v/2)]
    for center in (-L,0.,L):
        w=np.tanh((v-center)/2)
        cols.extend((1-w*w)*w**j for j in range(deg))
    z=np.stack(cols,axis=-1)
    return np.concatenate([z,1j*z],axis=-1)

def curve(c,deg,x,n=2400):
    # Oriented bottom and top. Integrate each step by a 4-node Gauss
    # rule, using the leading exponential tail at each of the two ends.
    M=(1+c)/(1-c)
    L=np.log(2*M)+16
    s=np.linspace(-L,L,n+1)
    a,w=np.polynomial.legendre.leggauss(4)
    v=(s[:-1,None]+s[1:,None])/2 + a[None,:]*(L/n)
    def increments(v):
        d=2*(1+M*np.cosh(v))/(M+np.cosh(v))**2
        d*=np.exp(features(v,c,deg)@x)
        return (d@w)*(L/n)
    amp=x[0]+1j*x[len(x)//2]
    minus=4j*M*np.exp(-L-amp)
    plus=4j*M*np.exp(-L+amp)
    bottom=np.r_[0.,-minus,-minus+np.cumsum(increments(v-1j*pi/2))]
    end=bottom[-1]+plus
    top=np.r_[end,end+plus,end+plus-np.cumsum(increments(v+1j*pi/2)[::-1])]
    return np.r_[bottom,top],abs(top[-1]-minus)

def simple(p):
    a=p;b=np.roll(p,-1);N=len(p)
    left=np.minimum(a.real,b.real);right=np.maximum(a.real,b.real)
    lo=np.minimum(a.imag,b.imag);hi=np.maximum(a.imag,b.imag)
    active=[]
    def side(i,z):return ((b[i]-a[i]).conjugate()*(z-a[i])).imag
    for i in np.argsort(left):
        active=[j for j in active if right[j]>=left[i]]
        for j in active:
            if max(lo[i],lo[j])>min(hi[i],hi[j]):continue
            if abs(i-j) in (1,N-1):continue
            if side(i,a[j])*side(i,b[j])<0 and side(j,a[i])*side(j,b[i])<0:return False
        active.append(i)
    return True

class Full(Elements):
    def __init__(self,c,p,q,tail,maxh,nt,r,deg):
        M=(1+c)/(1-c)
        s,t=mesh(M,tail,maxh,nt)
        s=np.r_[-s[:0:-1],s];t=np.r_[-t[:0:-1],t]
        ns,nt=len(s)-1,len(t)-1
        S=[interval(a,b,p,r,q) for a,b in zip(s,s[1:])]
        T=[interval(a,b,p,r,q) for a,b in zip(t,t[1:])]
        count=p+1-r
        def ids(i,n):
            return np.r_[i*r:(i+2)*r,(n+1)*r+i*(count-r):(n+1)*r+(i+1)*(count-r)]
        def keep(n):
            z=np.ones(n*count+r,dtype=bool)
            z[:r]=False;z[n*r:(n+1)*r]=False
            return z
        nx,ny=ns*count+r,nt*count+r
        G=np.arange(nx*ny).reshape(nx,ny)
        I=[];en=[];V=[];weights=[];psi=[]
        for i,(xx,wx,X) in enumerate(S):
            for j,(yy,wy,Y) in enumerate(T):
                I.append(G[np.ix_(ids(i,ns),ids(j,nt))].ravel())
                def gram(v,w):return v.T@(w[:,None]*v)
                en.append(np.kron(gram(X[1],wx),gram(Y[0],wy))+np.kron(gram(X[0],wx),gram(Y[1],wy)))
                if r==1:V.append(np.kron(X[0],Y[0]))
                else:V.append(np.kron(X[2],Y[0])+np.kron(X[0],Y[2]))
                J=map2(xx,yy,M,0.)
                weights.append((np.outer(wx,wy)*(J if r==1 else 1/J)).ravel())
                arg=(xx[:,None]+1j*yy[None,:]).ravel()
                psi.append((2 if r==1 else -2)*features(arg,c,deg).real)
        self.I=np.array(I);self.V=np.array(V);self.energy=np.array(en)
        self.weights=np.array(weights);self.psi=np.array(psi)
        self.r=r;self.sign=2*r-3;self.dof=nx*ny;self.shape=(self.dof,)*2
        m=(p+1)**2
        self.indices=np.repeat(self.I,m,axis=1).ravel(),np.tile(self.I,(1,m)).ravel()
        self.E=self.assemble(self.energy)
        ij=np.flatnonzero(np.outer(keep(ns),keep(nt)))
        E=self.E[ij,:][:,ij].tocsc()
        op=None
        if r==1:
            fact=splu(E)
            op=LinearOperator(E.shape,matvec=fact.solve,dtype=float)
        rng=np.random.default_rng(1955)
        self.cases=[(ij,E,op,rng.normal(size=len(ij)),(0,0))]

class Search(Problem):
    def __init__(self,c,p=5,tail=10.,maxh=2.,nt=1,deg=4,q=None):
        q=q or p+8
        self.c=c;self.deg=deg
        self.params=dict(c=c,p=p,q=q,tail=tail,maxh=maxh,nt=nt,deg=deg)
        self.ops=[Full(c,p,q,tail,maxh,nt,r,deg) for r in (1,2)]
        self.a=self.ops[0].psi.shape[2]
    def record(self,x,k=12):
        (D,_,_),(B,_,_)=self.solve(x,k)
        p,err=curve(self.c,self.deg,x)
        geom=dict(polyline_simple=bool(simple(p)),endpoint_error=err,
                  area=.5*np.sum((np.conj(p)*np.roll(p,-1)).imag))
        params=dict(self.params,coefficients=x.tolist(),**geom)
        return row('unrestricted deformed strip',2,'full strip spectral elements',params,D,B,k)
    def optimize(self,k,x,mode='ratio',reg=.00045,steps=42,limit=.16):
        log=[]
        for eps in (.0015,.00004,.000001):
            def fun(a):
                f,g=self.objective(a,k,mode,eps)
                return f+reg*(a@a),g+2*reg*a
            res=minimize(fun,x,jac=True,method='L-BFGS-B',bounds=[(-limit,limit)]*self.a,
                         options=dict(maxiter=steps,ftol=1.e-12,gtol=2.e-7))
            x=res.x
            log.append((int(res.nit),int(res.nfev),bool(res.success)))
        return x,log

def check():
    rng=np.random.default_rng(2861)
    pr=Search(.48)
    x=.032*rng.normal(size=pr.a)
    for k,mode in [(2,'ratio'),(2,'buc'),(2,'dir'),(6,'ratio'),(10,'ratio')]:
        _,g=pr.objective(x,k,mode,.001)
        d=rng.normal(size=pr.a);d/=np.linalg.norm(d)
        h=1.e-5
        numeric=(pr.objective(x+h*d,k,mode,.001)[0]-pr.objective(x-h*d,k,mode,.001)[0])/(2*h)
        print('directional derivative',k,mode,g@d,numeric,abs(g@d-numeric),flush=True)
        assert abs(g@d-numeric)<1.e-5
    from strip_lobes import strip
    for c in (0.,.38,.85):
        test=Search(c,p=7,nt=1,tail=12.,maxh=1.6)
        d=test.record(np.zeros(test.a),8)
        a=strip(c,0.,8,7,15,12.,1.6,1)
        for index,label in enumerate(('D','B')):
            err=max(abs(np.array(d[label])/a[index]*(2*(1-c))**2-1))
            print('full vs split, zero coefficients',c,label,err,flush=True)
            assert err<5.e-6

def main(group):
    tasks=[(k,'ratio') for k in (2,4,6,8,10,12)]+[(2,'buc'),(2,'dir')]
    rng=np.random.default_rng(83000+group)
    folder=OUT/f'free_{group}.jsonl'
    with folder.open('w') as fp:
        for c in ((.20,.52,.76,.91) if group==0 else (.32,.64,.85,.96)):
            p=Search(c,p=5 if group==0 else 6)
            ref=Search(c,p=9,nt=2,maxh=1.45,tail=14.)
            for k,mode in tasks:
                t=time.perf_counter()
                seed=rng.normal(scale=.032,size=p.a)
                x,log=p.optimize(k,seed,mode,steps=32,limit=.126 if group==0 else .16)
                for solver in (p,ref):
                    r=solver.record(x)
                    r['params'].update(group=group,mode=mode,index=k,history=log)
                    save(r,fp)
                    print('trial',c,k,mode,solver.params['p'],*score(r,k),r['params']['polyline_simple'],
                          'time',round(time.perf_counter()-t,2),flush=True)

if __name__=='__main__':
    if len(sys.argv)==1: check()
    else: main(int(sys.argv[1]))
