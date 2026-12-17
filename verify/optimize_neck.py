"""Adversarial optimization of conformal neck weights, with analytic eigenvalue derivatives.

At each base dumbbell write f' = G' exp(sum alpha_j h_j) on a strip. The
bounded, even, real-on-the-real-axis functions h_j are localized near the
neck or the lobe center. Sector problems use both reflection parities.
The optimizer does not impose injectivity. Check it separately. A lower
computed ratio requires higher resolution, injectivity, and bounds in both
directions before any inference about the conjecture.
"""
from spectra import np,OUT,pi,row,save
from strip_lobes import mesh,interval,map2
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh,splu,LinearOperator
from scipy.optimize import minimize
from scipy.special import logsumexp
import time,sys

def profiles(v,c,deg):
    M=(1+c)/(1-c)
    x=np.log(2*M)
    out=[]
    for a in [0.,x]:
        for j in range(deg):
            if a==0. and j%2:continue
            def phi(w):
                r=np.tanh((w-a)*.5)
                return (1-r*r)*r**j
            out.append((phi(v)+phi(-v))/(2 if not a else 1))
    return np.stack(out,axis=-1)

def boundary(c,alpha,deg,n=2000):
    # Integrate forward on upper right quarter. Symmetry fixes s=0, Re G=0.
    M=(1+c)/(1-c); L=np.log(2*M)+24
    s=np.linspace(0,L,n+1)
    v=s+1j*pi/2
    dG=2*(1+M*np.cosh(v))/(M+np.cosh(v))**2
    d=dG*np.exp(profiles(v,c,deg)@alpha)
    u=np.cumsum(np.r_[0,(d[1:]+d[:-1])*(s[1]-s[0])*.5])
    u-=1j*u[-1].imag
    return u

def screen(c,alpha,deg):
    u=boundary(c,alpha,deg)
    # Heuristic polyline test, not a proof. No dependence on shapely required.
    # Sweep in the real coordinate. Strict crossings are sufficient to reject a shape.
    def simple_curve(u):
        a=u[:-1];b=u[1:]
        left=np.minimum(a.real,b.real);right=np.maximum(a.real,b.real)
        active=[]
        def side(i,z):return ((b[i]-a[i]).conjugate()*(z-a[i])).imag
        for i in np.argsort(left):
            active=[j for j in active if right[j]>=left[i]]
            for j in active:
                if abs(j-i)<2:continue
                if side(i,a[j])*side(i,b[j])<0 and side(j,a[i])*side(j,b[i])<0:return False
            active.append(i)
        return True
    simple=simple_curve(u)
    return dict(polyline_simple=simple,upper_right=bool(min(u[1:].real)>0 and min(u[:-1].imag)>0),
                neck=float(u[0].imag),lobe=float(max(u.imag)),extent=float(u[-1].real))

class Elements:
    def __init__(self,c,p,q,tail,maxh,nt,r,deg):
        M=(1+c)/(1-c)
        s,t=mesh(M,tail,maxh,nt)
        ns,nt=len(s)-1,len(t)-1
        S=[interval(a,b,p,r,q) for a,b in zip(s,s[1:])]
        T=[interval(a,b,p,r,q) for a,b in zip(t,t[1:])]
        count=p+1-r
        def ids(i,n):
            left=np.arange(r)+i*r
            return np.r_[left,left+r,(n+1)*r+(count-r)*i+np.arange(count-r)]
        nx,ny=ns*count+r,nt*count+r
        G=np.arange(nx*ny).reshape(nx,ny)
        I=[];energy=[];V=[];weights=[];psi=[]
        for i,(x,wx,X) in enumerate(S):
            for j,(y,wy,Y) in enumerate(T):
                idx=G[np.ix_(ids(i,ns),ids(j,nt))].ravel()
                I.append(idx)
                def gr(v,w):return v.T@(w[:,None]*v)
                E=np.kron(gr(X[1],wx),gr(Y[0],wy))+np.kron(gr(X[0],wx),gr(Y[1],wy))
                energy.append(E)
                if r==1:V.append(np.kron(X[0],Y[0]))
                else:V.append(np.kron(X[2],Y[0])+np.kron(X[0],Y[2]))
                J=map2(x,y,M,0.)
                weights.append((wx[:,None]*wy[None,:]*(J if r==1 else 1/J)).ravel())
                psi.append((2*(3-2*r)*profiles((x[:,None]+1j*y[None,:]).ravel(),c,deg)).real)
        self.I=np.array(I)
        self.V=np.array(V)
        self.energy=np.array(energy)
        self.weights=np.array(weights)
        self.psi=np.array(psi)
        self.r=r
        self.sign=2*r-3
        self.dof=nx*ny
        self.shape=(nx*ny,)*2
        k=(p+1)**2
        self.indices=np.repeat(self.I,k,axis=1).ravel(),np.tile(self.I,(1,k)).ravel()
        self.E=self.assemble(self.energy)
        self.cases=[]
        def keep(n,a):
            t=np.ones(n*count+r,dtype=bool)
            t[n*r:(n+1)*r]=False
            if a==-1:t[0]=False
            elif r==2:t[1]=False
            return t
        rng=np.random.default_rng(826)
        for a in (-1,1):
            for b in (-1,1):
                ij=np.flatnonzero(np.outer(keep(ns,a),keep(nt,b)))
                E=self.E[ij,:][:,ij].tocsc()
                op=None
                if r==1:
                    fact=splu(E)
                    op=LinearOperator(E.shape,matvec=fact.solve,dtype=float)
                self.cases.append((ij,E,op,rng.normal(size=len(ij)),(a,b)))
    def assemble(self,tensor):
        V=sp.csc_matrix((tensor.ravel(),self.indices),shape=self.shape)
        return ((V+V.T)*.5).tocsc()
    def solve(self,alpha,k):
        w=self.weights*np.exp(self.psi@alpha)
        F=self.assemble(np.swapaxes(self.V,1,2)@(self.V*w[:,:,None]))
        vals=[];derivs=[];sym=[]
        for idx,E,op,seed,par in self.cases:
            Z=F[idx,:][:,idx].tocsc()
            if self.r==1:A,B=E,Z
            else:
                A,B=Z,E
                # Diagonal scaling for the highly nonuniform weight near infinity.
                T=sp.diags(A.diagonal()**(-.5),format='csc')
                A=(T@A@T).tocsc();B=(T@B@T).tocsc()
            val,Y=eigsh(A,k=k,M=B,sigma=0.,OPinv=op,which='LM',v0=seed,ncv=max(15,3*k),tol=1.e-10)
            if self.r==2:Y=T@Y
            U=np.zeros((self.dof,k)); U[idx]=Y
            dens=(self.V@U[self.I])**2*w[:,:,None]
            grad=self.sign*np.einsum('bqi,bqj->ij',dens,self.psi)/np.sum(dens,axis=(0,1))[:,None]
            vals.extend(val);derivs.extend(grad);sym.extend([par]*k)
        j=np.argsort(vals)[:k]
        return np.array(vals)[j],np.array(derivs)[j],np.array(sym)[j]

class Problem:
    def __init__(self,c,p=6,tail=10,maxh=2.,nt=1,deg=5,q=None):
        q=q or p+6
        self.c=c;self.deg=deg
        self.params=dict(c=c,p=p,q=q,tail=tail,maxh=maxh,nt=nt,deg=deg)
        self.ops=[Elements(c,p,q,tail,maxh,nt,r,deg) for r in (1,2)]
        self.a=self.ops[0].psi.shape[2]
    def solve(self,x,k):
        D,B=[op.solve(x,k+1) for op in self.ops]
        return D,B
    def record(self,x,k=8):
        (D,_,SD),(B,_,SB)=self.solve(x,k)
        geometry=screen(self.c,x,self.deg)
        params=dict(self.params,coefficients=x.tolist(),Dparities=SD.tolist(),Bparities=SB.tolist(),**geometry)
        return row('deformed strip',2,'reflection spectral elements',params,D,B,k)
    def objective(self,x,k,mode,eps=.001):
        (d,g,s),(b,h,t)=self.solve(x,k+2)
        def sm(v,m,inds,sign):
            y=sign*np.log(v[inds])/eps
            l=logsumexp(y)
            return np.exp(sign*l*eps),np.exp(y-l)@m[inds]
        D,G=sm(d,g,slice(k,None),-1)
        B,H=sm(b,h,slice(0,k),+1)
        if mode=='ratio':
            return np.log(B/D),H-G
        if mode=='dir':
            return (d[k-1]-D)/d[0],(d[k-1]*g[k-1]-D*G-(d[k-1]-D)*g[0])/d[0]
        if mode=='buc':
            return (B-d[k-1])/d[0],(B*H-d[k-1]*g[k-1]-(B-d[k-1])*g[0])/d[0]
        raise ValueError(mode)
    def optimize(self,k,mode,x=None,limit=.12,reg=.001,steps=35):
        if x is None:x=np.zeros(self.a)
        for eps in (.002,.00005,.000001):
            def objective(a):
                f,g=self.objective(a,k,mode,eps)
                return f+reg*(a@a),g+2*reg*a
            res=minimize(objective,x,jac=True,method='L-BFGS-B',bounds=[(-limit,limit)]*self.a,
                         options=dict(maxiter=steps,ftol=1.e-12,gtol=1.e-7))
            x=res.x
        return x

def score(record,k):
    D=record['D'];B=record['B']
    return tuple(round(v,10) for v in (B[k-1]/D[k],(D[k]-D[k-1])/D[0],(B[k-1]-D[k-1])/D[0]))
def main():
    mode=sys.argv[1];k=int(sys.argv[2]);p=int(sys.argv[3])
    with (OUT/f'opt_{mode}_{k}_{p}.jsonl').open('w') as fp:
        for c in (.2,.4,.6,.75,.85,.92,.96,.98):
            t=time.perf_counter()
            pr=Problem(c,p=p)
            x=pr.optimize(k,mode)
            r=pr.record(x,max(k,8))
            print('coarse',c,mode,k,*score(r,k),'time',round(time.perf_counter()-t,2),flush=True)
            save(r,fp)
            hi=Problem(c,p=9,tail=14,maxh=1.5,nt=2)
            rr=hi.record(x,max(k,8))
            save(rr,fp)
            print('fine',c,mode,k,*score(rr,k),screen(c,x,pr.deg),flush=True)
if __name__=='__main__':main()
