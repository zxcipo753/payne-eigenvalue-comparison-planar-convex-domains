"""Generate the finite shape certificate. The search uses floats. The
independent acceptance tests in verify_unconditional.py use integers."""
from spectra import np,interval_matrices
from fractions import Fraction as F
from pathlib import Path
from scipy.linalg import eigh
from functools import lru_cache
import json
from math import floor,ceil
from uncond_fan import fan,pattern,geometry,boundary
from verify_unconditional import (verify,table_ok,check_table,LEFT,RIGHT,TAB,TIME,
                                  GRID as GR,N)
@lru_cache(1200)
def localmaps(Q,k,par,M):
    tri,blocks=fan(k)
    maps,n=pattern(Q,k,par,tri)
    F=np.zeros((3,n,n))
    for (w,s,r),d in zip(geometry(Q,M),maps):
        for i,j,x,y,z,b in blocks:
            l=d[i];h=d[j]
            if min(l,h)<0:continue
            vals=((x*s[0]+y*s[1]+z*s[2])/w,(x*r[0]+y*r[1]+z*r[2])/w,b*w)
            F[:,l,h]+=vals
            if h!=l:F[:,h,l]+=vals
    return F

def upper(P,A,N=5,M=128):
    d=[]
    for par in [1,2,0]:
        a,b,c=localmaps(P,N,par,M)
        vals=eigh(a/A**2+b,c,eigvals_only=True,subset_by_index=(0,1 if not par else 0))
        d.extend(vals)
    return sorted(d)[2]
from numba import njit
import time
@njit(cache=True)
def bounds(P,Q,M,N):
    # upper on y at x=j/N, normalized
    out=np.ones(N)
    for i in range(Q.shape[0]):
        x,y=Q[i,0],Q[i,1]
        if x>=M or y>=M:continue
        l=0.;h=1.e6
        for j in range(P.shape[0]):
            a,b=P[j,0],P[j,1]
            if a==x and b>y:return -np.ones(N)
            if a<x:l=max(l,(b-y)/(x-a))
            if a>x:h=min(h,(b-y)/(x-a))
        if l>h+1.e-8:return -np.ones(N)
        for j in range(N):
            dx=x/M-j/N
            out[j]=min(out[j],y/M+dx*(h if dx>=0 else l))
    return out

def partition(P,Q,M,N):
    p=np.array(P,dtype=float)
    q=np.array(Q,dtype=float).reshape(-1,2)
    f=bounds(p,q,M,N)
    g=bounds(p[:,::-1],q[:,::-1],M,N)
    return f,g

@njit(cache=True)
def phival(tab,j,p):
    if p< -120:p=-120.
    if p>=319:p=318.999
    i=int(p+120)
    return tab[j,i]+(tab[j,i+1]-tab[j,i])*(p+120-i)
@njit(cache=True)
def score(u,c,L,par,start):
    # minus test for 1d lower eigval on [0,L] with V constant each cell
    if c<1.e-6:return np.min(u)
    n=u.size
    D=c*(n/L)**2
    def check(s):
        prev=1.e100
        add=0.
        for l in range(n):
            t=(u[l]-s)/D
            if t<=-9.8696:return False
            r=t/(1+t/9.8696)/6
            a=1+2*r
            b=-1+r
            if l==0 and par:v=0.
            else:
                d=a+add
                if d<=0:return False
                v=b*b/d
            add=a-v
        return True
    l=np.min(u)
    h=max(l+100.,start+200.)
    while check(h):h+=1000.
    for _ in range(21):
        s=(l+h)*.5
        if check(s):l=s
        else:h=s
    return l
@njit(cache=True)
def test(tab,U,V,A,t,axis,c1,c2):
    b=9.8696/(1. if axis else 4.)
    a=9.8696/(4. if axis else 1.)/A**2
    N=U.size
    arr1=np.empty(N);arr2=np.empty(N)
    for i in range(N):
        w=max(U[i],.02)
        h=A*max(V[i],.02)
        b1=(t-2*b+c1)*h*h
        if b1>=319:return -1.e5,0.
        arr1[i]=phival(tab,axis,(t-2*a+c2)*w*w)/w**4
        arr2[i]=phival(tab,1-axis,b1)/h**4
    v1=score(arr1,c1,A,1-axis,0)
    v2=score(arr2,c2,1.,axis,0)
    return v1+v2-2*a*b,v1
@njit(cache=True)
def probe(tab,U,V,A,t,axis):
    if axis==1 and t<=20 and A<=4.5:return 1.,-1.,0.,0.
    opt=-1.e5;x=0.;y=0.;z=0.
    for r,d in [(0.,0.),(4.,.6),(2.,.05),(6.,2.),(9.,3.),(13.,5.),(1.,2.),(3.,0.),(6.,.15),(3.,1.5),(.1,.1),(2.,4.),(4.,4.),(8.,1.),(7.,2.),(5.,1.),(6.,.6)]:
        v,w=test(tab,U,V,A,t,axis,r,d)
        if v>opt:opt=v;x=r;y=d;z=w
        if opt>.04:break
    if opt<.04 and opt> -5.:
        for h in (1.,.55,.25,.1,.05):
            for i,j in [(1,0),(-1,0),(0,1),(0,-1)]:
                a=max(x+h*i,0.);b=max(y+.5*h*j,0.)
                v,w=test(tab,U,V,A,t,axis,a,b)
                if v>opt:opt=v;x=a;y=b;z=w
    return opt,x,y,z

def entries():
    vals=[]
    vs=interval_matrices(42)
    for r in (0,1):
        m,g,b=[v[r::2,r::2] for v in vs]
        row=[]
        for p in range(LEFT,RIGHT+1):
            est=floor(TAB*eigh(b-p*g,m,subset_by_index=(0,0),eigvals_only=True)[0])
            d=1
            while not table_ok(r,p,est-d):d*=2
            l=est-d;h=est
            while l+1<h:
                z=(l+h)//2
                if table_ok(r,p,z):l=z
                else:h=z
            row.append(min(row[-1],l) if row else l)
        vals.append(row)
    check_table(vals)
    return vals

def choose(P,Q,A,t,mode=0):
    p=np.array(P,dtype=float)
    q=np.array(Q,dtype=float).reshape(-1,2)
    V=[]
    for x,y in [(0,1),(1,0)]:
        f=bounds(p[:,(x,y)],q[:,(x,y)],GR,GR)[1:]*GR
        u=np.arange(1,GR)
        h=np.interp(u,p[:,x] if not x else p[::-1,x],p[:,y] if not x else p[::-1,y])
        dif=f-h
        # score by phase activity
        w=(np.sin(u*np.pi/GR)**2+.12) if not x else ((1+np.cos(u*np.pi/GR))/2+.07)
        m=(np.maximum(dif,0.)*w**.36)
        j=np.argmax(m)
        i=u[j];b=int(round(h[j]+dif[j]*.48))
        b=max(int(h[j]+1),min(b,int(f[j]-1.e-8)))
        if 0<b<GR and b<f[j]-1.e-9 and b>h[j]+1.e-9:V.append((m[j],(i,b) if not x else (b,i)))
    if not V:return None
    p=max(V)[1]
    return tuple(map(int,p))

def trial(tab,L,R,limit=20000):
    n=0
    def form(r):
        v,c,d,z=r
        if c==-1:return []
        return [str(round(u,6)) for u in (c,d,z-min(.005,v*.4))]
    def go(P,Q,depth):
        nonlocal n
        if n>=limit or depth>58:raise ArithmeticError
        n+=1
        V,U=partition(P,Q,GR,N)
        if np.min(V)<0 or np.min(U)<0:return None
        tau=ceil(upper(P,float(L),5,GR)*TIME)+1
        t=tau/TIME
        if t<=9.27:return [tau,[],[]]
        f=probe(tab,V,U,float(R),t,0)
        if f[0]>.01:
            g=probe(tab,V,U,float(R),t,1)
            if g[0]>.01:return [tau,form(f),form(g)]
        p=choose(P,Q,L,t)
        if p is None or p in P or p in Q:raise ArithmeticError
        return [p[0],p[1],go(boundary(P+(p,),GR),Q,depth+1),go(P,Q+(p,),depth+1)]
    st=time.time()
    tree=go(((0,GR),(GR,0)),(),0)
    print('A',L,R,'tree',n,'time',round(time.time()-st,3),flush=True)
    return tree,n

def generate():
    entries0=entries()
    tab=np.array(entries0)/TAB
    print('table ready',flush=True)
    lim=F(9,2)
    print('tail bound',upper(((0,GR),(GR,0)),float(lim),5,GR),flush=True)
    cases=[]
    def add(L,R):
        try:tree,n=trial(tab,L,R,4200)
        except ArithmeticError:
            if R-L<F(1,100):raise
            add(L,(L+R)/2)
            add((L+R)/2,R)
        else:cases.append([str(R),tree])
    L=F(1)
    while L<lim:
        step=F(12 if L<F(13,10) else (5 if L<F(5,2) else (10 if L<F(31,10) else 17)),100)
        R=min(L+step,lim)
        add(L,R)
        L=R
    return dict(table=entries0,cases=cases)

if __name__=='__main__':
    cert=generate()
    Path(__file__).with_name('unconditional_cert.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    verify(cert,True)
