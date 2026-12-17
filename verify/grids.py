"""Adversarial zero-extended finite differences on masks. Screening only.
D is the centered negative Laplacian restricted to the mask.
B=(D^2+E^T E,D), with E the EXTERIOR rows of the full stencil.
Omitting E explicitly changes the boundary condition to the wrong one.
"""
from spectra import np, OUT, row, save, pi
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.ndimage import label
import sys

def matrices(mask):
    p=np.pad(mask,1)
    I=np.flatnonzero(p)
    n=len(I)
    allrows=[];cols=[]
    for step in np.array(p.strides)//p.itemsize:
        for sign in [1,-1]:
            allrows.append(I+sign*step);cols.append(np.arange(n))
    allrows=np.concatenate(allrows)
    cols=np.concatenate(cols)
    F=sp.csc_matrix((np.full(len(cols),-1.),(allrows,cols)),shape=(p.size,n))
    F=F+sp.csc_matrix((np.full(n,2.*mask.ndim),(I,np.arange(n))),shape=F.shape)
    D=F[I].tocsc()
    H=(F.T@F).tocsc()
    return D,H

def fd(mask,h,k):
    D,H=matrices(mask)
    rs=np.random.default_rng(4825)
    def solve(A,M,n):
        # Oversample to avoid missing multiplicities.
        V=rs.normal(size=A.shape[0])
        m=min(n+6,A.shape[0]-1)
        pars={'sigma':0.,'which':'LM','return_eigenvectors':False,'tol':2.e-11,'v0':V,
              'ncv':min(len(V),max(4*m+1,55))}
        return np.sort(eigsh(A,k=m,M=M,**pars))[:n]/h**2
    return solve(D,None,k+1),solve(H,D,k)

def shape_mask(name,par,d,n):
    """Unit grid radius n. Geometry parameters are dimensionless."""
    L=par.get('bounds',[2.9,1.65,1.65])[:d]
    coords=[np.arange(-int(n*s)-1,int(n*s)+2)/n for s in L]
    X=np.meshgrid(*coords,indexing='ij',sparse=True)
    x,y=X[:2]; z=0 if d==2 else X[2]
    r2=x**2+y**2+z**2
    if name=='ball':m=r2<1
    elif name=='shell':m=(r2<1)&(r2>par['a']**2)
    elif name=='ellipsoid':m=(x/par['a'])**2+y**2+(z/par.get('b',1.))**2<1.
    elif name=='superellipsoid':
        p=par['p']; m=np.abs(x/par['a'])**p+np.abs(y)**p+np.abs(z)**p<1.
    elif name=='dumbbell':
        c=par['c']; b=par['b']; off=par['off']; w=par['w']
        t=(x+c)/(2*c)
        curve=off*t+par.get('bend',0.)*np.sin(pi*t)
        m=((x+c)**2+y**2+z**2<1.) | ((x-c)**2+(y-off)**2+z**2<b*b)
        m |= ((y-curve)**2+z**2<w*w)&(np.abs(x)<c)
    elif name=='multilobe':
        l=par['l']
        m=r2<par['rim']**2
        for i in range(l):
            c,s=np.cos(i*2*pi/l),np.sin(i*2*pi/l)
            size=par['r']*(1+par.get('q',0)*s)
            m=m|((x-c)**2+(y-s)**2+z**2<size**2)
            m=m|((np.abs(x*c+y*s-.5)<.5)&((x*s-y*c)**2+z**2<par['rim']**2))
    elif name=='star':
        if d==2:
            t=np.arctan2(y,x)
            val=sum(a*np.cos(j*t+o) for j,a,o in par['waves'])
        else:
            t=np.arctan2(y,x)
            s=z/np.sqrt(np.maximum(r2,1.e-12))
            val=sum(a*np.cos(j*t+o)*(1-s*s)**(j/2) for j,a,o in par['waves'])+par.get('pz',0.)*(5*s**3-3*s)*.5
        m=r2<(1+val)**2
    elif name=='polygon':
        s=par['sides']
        val=maxval=None
        for j in range(s):
            w=2*pi*j/s
            f=x*np.cos(w)+y*np.sin(w)
            maxval=f if maxval is None else np.maximum(f,maxval)
        m=(maxval<np.cos(pi/s))&(np.abs(z)<1.)
    elif name=='octahedron':m=(np.abs(x)+np.abs(y)+np.abs(z))<1.3
    elif name=='tetrahedron':
        m=np.maximum.reduce(np.broadcast_arrays(x+y+z,x-y-z,-x+y-z,-x-y+z))<1.15
    elif name=='crescent':
        m=(r2<1.)&((x-par['x'])**2+y**2+z**2>par['a']**2)
    else:raise KeyError(name)
    assert all((not m.take([0,m.shape[j]-1],axis=j).any()) for j in range(d)),('clipped',name,par)
    return m

def sample(name,par,d,n,k):
    m=shape_mask(name,par,d,n)
    p=dict(par,n=n,nodes=int(m.sum()),components=label(m)[1])
    return row(name,d,'zero-extended FD',p,*fd(m,1/n,k),k)

def cases(d):
    yield 'ball',{}
    for a in (.25,.6):yield 'shell',dict(a=a)
    for a in (1.05,1.35,1.55,1.7,1.9,2.2):yield 'ellipsoid',dict(a=a)
    for p in (1.35,3.,5.,10.):
        for a in (1.5,1.65):yield 'superellipsoid',dict(p=p,a=a)
    for s in (3,4,5,6,8,12):yield 'polygon',dict(sides=s)
    if d==3:
        yield 'octahedron',{}
        yield 'tetrahedron',{}
    for j in (2,3,4,5,7):
        for a in (.08,.22,.39):
            yield 'star',dict(waves=[[j,a,0.]])
    yield 'star',dict(waves=[[2,.18,.24],[3,.12,.71],[5,.15,1.2]],pz=.09)
    for b,off,bend in ((1.,0.,0.),(.95,.13,0.),(.8,.35,.29),(.7,.12,-.3)):
        for c,w in ((.75,.2),(.95,.12),(1.05,.18),(1.25,.1),(1.16,.35),(1.13,.55)):
            yield 'dumbbell',dict(c=c,w=w,b=b,off=off,bend=bend)
    for l in (3,4,5,6):
        for r,q in ((.48,.1),(.6,0.),(.75,.15)):
            yield 'multilobe',dict(l=l,r=r,q=q,rim=.13,bounds=[2,2,1.5])
    for a,x in ((.15,.3),(.4,.3),(.65,.25),(.8,.45),(.95,.56)):yield 'crescent',dict(a=a,x=x)
def main():
    d=int(sys.argv[1]); n=int(sys.argv[2]); k=int(sys.argv[3])
    OUT.mkdir(exist_ok=True)
    with (OUT/f'grid{d}_{n}.jsonl').open('w') as f:
        for name,par in cases(d):
            r=sample(name,par,d,n,k)
            save(r,f)
            print(name,r['params']['nodes'],round(r['ratio2'],6),round(r['min_even_ratio'],6),r['argmin_even'],flush=True)
if __name__=='__main__':main()
