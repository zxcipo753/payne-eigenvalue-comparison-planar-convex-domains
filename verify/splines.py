"""Independent conforming Galerkin screen using tensor B-splines on voxel domains.
On a mesh of unit spacing, the B2 mass, derivative, second-derivative stencils
are (1,26,66,26,1)/120, (-1,-2,6,-2,-1)/6, (1,-4,6,-4,1).
They come from integrating translates of the three-piece quadratic B-spline.
Restrict to translates whose full supports lie in the union of marked cells.
Use C0 tensor hat functions for the membrane on the same union.
"""
from grids import shape_mask,sp,eigsh,row,save,OUT,np,label,cases
from scipy.ndimage import minimum_filter
from itertools import product
import sys,json
ST={1:((np.array([1,4,1])/6),np.array([-1.,2,-1])),
    2:((np.array([1,26,66,26,1])/120),np.array([-1,-2,6,-2,-1])/6,np.array([1.,-4,6,-4,1]))}

def assembly(mask,p):
    # Mask indexed by mesh cells. Identify supports by the least-indexed cell.
    d=mask.ndim
    inside=minimum_filter(mask.astype('uint8'),size=p+1,mode='constant',cval=0)
    coords=np.argwhere(inside)
    n=len(coords)
    indices=np.full(np.array(mask.shape)+2*p,-1,dtype=int)
    indices[tuple((coords+p).T)]=np.arange(n)
    I=[];J=[];Av=[];Mv=[]
    for off in product(range(-p,p+1),repeat=d):
        if off < (0,)*d:continue
        dest=indices[tuple((coords+p+off).T)]
        take=np.flatnonzero(dest>=0)
        if len(take)==0:continue
        w=np.array([[m[o+p] for o in off] for m in ST[p]])
        mass=w[0].prod()
        G=mass*np.sum(w[1]/w[0])
        if p==2:
            H=mass*(np.sum(w[2]/w[0]) + (np.sum(w[1]/w[0]))**2 - np.sum((w[1]/w[0])**2))
            a,m=H,G
        else:a,m=G,mass
        if off==(0,)*d:a*=.5;m*=.5
        I.append(take);J.append(dest[take])
        Av.append(np.full(len(take),a));Mv.append(np.full(len(take),m))
    idx=np.concatenate(I),np.concatenate(J)
    def sparse(vals):
        F=sp.csc_matrix((np.concatenate(vals),idx),shape=(n,n))
        return (F+F.T).tocsc()
    return sparse(Av),sparse(Mv)
def probe(mask,h,k):
    def work(p,num):
        A,M=assembly(mask,p)
        n=A.shape[0]
        rng=np.random.default_rng(1907)
        assert n>num+5
        vals=eigsh(A,num+5,M=M,sigma=0.,which='LM',tol=1e-10,ncv=min(n,max(45,4*(num+5))),v0=rng.normal(size=n),return_eigenvectors=False)
        return np.sort(vals)[:num]/h**2
    return work(1,k+1),work(2,k)
def sample(name,par,d,n,k):
    mask=shape_mask(name,par,d,n)
    p=dict(par,n=n,cells=int(mask.sum()),components=label(mask)[1])
    active=minimum_filter(mask.astype('uint8'),size=3,mode='constant',cval=0)
    p['core_components']=label(active)[1]
    return row(name,d,'B1/B2 spline Ritz',p,*probe(mask,1/n,k),k)
def candidates(d):
    uniq=set()
    for file in sorted(OUT.glob(f'grid{d}_*.jsonl')):
        for line in file.open():
            r=json.loads(line)
            name=r['shape'];params={k:v for k,v in r['params'].items() if k not in ('nodes','components','n')}
            if r['min_even_ratio']<=1. or (name=='dumbbell' and params['b']==.95 and params['c'] in (1.05,1.16,1.25)) or (name=='star' and params['waves'][0][0]==2 and params['waves'][0][1]==.22) or name=='ball':
                key=(name,str(params))
                if key not in uniq:
                    uniq.add(key)
                    yield name,params
if __name__=='__main__':
    d=int(sys.argv[1]); ns=list(map(int,sys.argv[2:]))
    for n in ns:
        with (OUT/f'spline{d}_{n}.jsonl').open('w') as f:
            for name,params in candidates(d):
                r=sample(name,params,d,n,8)
                save(r,f)
                print(d,n,name,r['params']['core_components'],*['%.7f'%y for y in [r['ratio2'],r['B'][3]/r['D'][4],r['min_even_ratio']]],flush=True)
