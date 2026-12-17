"""Separated spectra and clamped Galerkin probes. No FEM value here is a proof."""
import os
for _key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[_key]='1'
from pathlib import Path
from functools import lru_cache, reduce
from itertools import product
from math import comb, pi
import json
import numpy as np
from numpy.polynomial.legendre import Legendre,leggauss
from scipy.linalg import eigvalsh
from scipy.special import jv
from scipy.optimize import brentq

OUT=Path(__file__).resolve().parent/'data'
def save(row,fp):
    fp.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
    fp.flush()

def row(name,d,method,parameters,D,B,k):
    D,B=map(np.array,(D[:k+1],B[:k]))
    assert len(B)==k and len(D)==k+1
    assert np.all(np.diff(D)>=0) and np.all(np.diff(B)>=0) and D[0]>0 and B[0]>0
    ratios=B/D[1:]
    j=2*int(np.argmin(ratios[1::2]))+2
    return dict(shape=name,dim=d,method=method,params=parameters,kmax=k,D=D.tolist(),B=B.tolist(),
                ratio2=ratios[1].item(),min_even_ratio=ratios[j-1].item(),argmin_even=j)

def harmonic_mult(d,l):
    return comb(l+d-1,d-1)-(comb(l+d-3,d-1) if l>=2 else 0)

@lru_cache(maxsize=None)
def bessel_zeros(order,n):
    # Integer and half-integer orders >=0. Start at order (below the first zero).
    x=max(0.01,order); ans=[]
    f=lambda y:jv(order,y)
    while len(ans)<n:
        y=x+1.0
        if np.signbit(f(x))!=np.signbit(f(y)):
            ans.append(brentq(f,x,y,xtol=1.e-14))
        x=y
    return np.array(ans)

def ball(d,k):
    D=[];B=[]
    for ell in range(k+2):
        m=harmonic_mult(d,ell)
        for values,shift in [(D,0),(B,1)]:
            roots=bessel_zeros(ell+(d-2)*0.5+shift,1+(k+1)//m)
            values.extend(np.repeat(roots**2,min(k+1,m)).tolist())
            values.sort()
            del values[k+1:]
        # Both families strictly increase in order for each radial index.
        if min(len(D),len(B))>k and min(bessel_zeros(ell+(d-2)*0.5,1))**2>max(B[k-1],D[k]):break
    return np.array(D[:k+1]),np.array(B[:k])

def interval(k):
    D=np.arange(1,k+2,dtype=float)**2
    B=[]
    for m in range(1,k//2+2):
        z=brentq(lambda x:np.sin(x)-x*np.cos(x),m*pi,(m+.5)*pi)
        B.extend([4*m*m,(2*z/pi)**2])
    return D,np.array(B[:k])

@lru_cache(maxsize=32)
def basis(n,order,Q):
    """Derivatives for integrated Legendre finite-dimensional subspaces of H^order_0."""
    x,w=leggauss(Q)
    Ps=[Legendre.basis(j).integ(order,lbnd=-1) for j in range(order,n+order)]
    f=[np.column_stack([p.deriv(j)(x) for p in Ps]) for j in range(order+1)]
    return x,w,f

def gram(U,w):
    A=U.T@(w[:,None]*U)
    return (A+A.T)*0.5

def ritz(A,M,cap):
    return eigvalsh(A,M,subset_by_index=[0,min(len(M),cap)-1],check_finite=False)

def shell(d,a,k,n=30):
    """Inner radius a, outer radius 1. Legendre Ritz, independent bases for the two pencils."""
    D=[];B=[]
    assert 0<a<1
    assert n>=k+1
    L=(1-a)*0.5
    Q=max(n+12, int(8/np.sqrt(a))+4)
    x,w,(u,du)=basis(n,1,Q)
    _,_,(v,dv,ddv)=basis(n,2,Q)
    r=a+L*(x+1)
    w=w*r**(d-1)*L
    du,dv,ddv=du/L,dv/L,ddv/L**2
    M=gram(u,w); S=gram(du,w); V=gram(u,w/r**2)
    T=gram(dv,w); U=gram(v,w/r**2)
    Lap=ddv+(d-1)*dv/r[:,None]
    for ell in range(10000):
        c=ell*(ell+d-2)
        # Both pencils bounded below by the angular term alone (Cauchy for buckling).
        if len(D)>k and len(B)>=k and c>max(D[k],B[k-1]):break
        m=min(harmonic_mult(d,ell),k+1)
        for vals,A,Z in [(D,S+c*V,M),(B,gram(Lap-c*v/r[:,None]**2,w),T+c*U)]:
            vals.extend(np.repeat(ritz(A,Z,1+k//m),m).tolist())
            vals.sort()
            del vals[k+1:]
    else:raise ArithmeticError('angular loop did not finish')
    return np.array(D[:k+1]),np.array(B[:k])

@lru_cache(maxsize=48)
def interval_matrices(N):
    x,w,fs=basis(N,2,N+5)
    return [gram(v,w) for v in fs]

def box(lengths,k,N=16):
    """Exact separated Dirichlet. Tensor double-integral Legendre clamped Ritz."""
    d=len(lengths)
    if isinstance(N,int):N=(N,)*d
    grid=np.ix_(*[(np.arange(1,k+2,dtype=float)*pi/L)**2 for L in lengths])
    D=np.sort(sum(grid).ravel())[:k+1]
    B=[]
    for parity in product((0,1),repeat=d):
        mats=[]
        for n,p,L in zip(N,parity,lengths):
            mats.append([mm[p::2,p::2]*(2/L)**(2*j) for j,mm in enumerate(interval_matrices(n))])
        def integral(indices):
            return reduce(np.kron,[a[indices.count(i)] for i,a in enumerate(mats)])
        G=sum(integral([i]) for i in range(d))
        H=sum(integral([i,j]) for i in range(d) for j in range(d))
        B.extend(ritz(H,G,k).tolist())
    return D,np.sort(B)[:k]

def main():
    OUT.mkdir(exist_ok=True)
    with (OUT/'separated.jsonl').open('w') as f:
        k=80
        save(row('interval',1,'tan z = z',{'length':pi},*interval(k),k),f)
        for d in (2,3,4,5,6,10,20,48,100,200):
            save(row('ball',d,'Bessel zeros',{'radius':1},*ball(d,k),k),f)
        k=24
        for d in (2,3):
            for a in (.004,.01,.025,.05,.1,.2,.3,.4,.5,.6,.7,.8,.85,.9,.93,.95):
                for n in (30,46):
                    save(row('annulus' if d==2 else 'spherical shell',d,'radial Ritz',{'a':a,'n':n},*shell(d,a,k,n),k),f)
        for aspect in (1,1.02,1.1,1.2,1.35,1.5,1.6,1.7,2,2.5,3,4,5,7,10,16,25):
            for n in (18,26):
                lengths=(aspect,1.)
                N=(min(4*n,int(n*np.sqrt(aspect))),n)
                save(row('rectangle',2,'tensor Ritz',{'L':lengths,'N':N},*box(lengths,k,N),k),f)
        k=14
        for lengths in [(1,1,1),(1.2,1,1),(1.5,1.25,1),(2,1,1),(2,2,1),(3,1,1),(3,2,1),(5,3,1)]:
            for n in (8,12):
                N=tuple(n+2*int(t>1.5) for t in lengths)
                save(row('cuboid',3,'tensor Ritz',{'L':lengths,'N':N},*box(lengths,k,N),k),f)

if __name__=='__main__':main()
