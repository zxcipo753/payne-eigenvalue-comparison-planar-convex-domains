"""Exact fan-mesh matrices on symmetric polygons. Shared with verification."""
from math import factorial
from functools import lru_cache
from fractions import Fraction as F
from verify_ellipses import eigbound

def hull(P):
    out=[]
    for c in sorted(set(P)):
        x,y=c
        while out and x==out[-1][0]:out.pop()
        while len(out)>1:
            a,b=out[-2];e,f=out[-1]
            if (e-a)*(y-f)<(f-b)*(x-e):break
            out.pop()
        out.append(c)
    return tuple(out)
@lru_cache(None)
def fan(k):
    tri=[(i,j,k-i-j) for i in range(k) for j in range(k-i)]
    def df(v,s):
        z=[]
        for k,t in [(s,1),(2,-1)]:
            if not v[k]:continue
            w=list(v)
            w[k]-=1
            z.append((tuple(w),t*v[k]))
        return z
    def I(x,y):
        i,j,h=(a+b for a,b in zip(x,y))
        return factorial(i)*factorial(j)*factorial(h)
    def K(x,y,a,b):
        return sum(p*q*I(v,w) for v,p in df(x,a) for w,q in df(y,b))*(2*k+1)*(2*k+2)
    blocks=[]
    for i,x in enumerate(tri):
        for j,y in enumerate(tri):
            if i>j:continue
            blocks.append((i,j,K(x,y,0,0),K(x,y,0,1)+K(x,y,1,0),K(x,y,1,1),I(x,y)))
    return tri,blocks

def pattern(points,k,par,tri):
    # Vertices ordered from vertical to horizontal axis. Local coordinates
    # u and v point to the two vertices in the current sector.
    N=len(points)-1
    maps=[]
    for m in range(N):
        row=[]
        for i,j,h in tri:
            if i==j==0:addr=(-1,0,0) if not par else None
            elif j==0:addr=(2*m,i,0) if m or not (par&1) else None
            elif i==0:addr=(2*m+2,j,0) if m+1<N or not (par&2) else None
            else:addr=(2*m+1,i,j)
            row.append(addr)
        maps.append(row)
    # Eliminate bubble variables before the end shared by two sectors.
    def order(a):
        i,x,y=a
        return 2*i+1 if i%2 or i==-1 else 2*i+4
    d={p:i for i,p in enumerate(sorted({a for r in maps for a in r if a is not None},
                                       key=lambda a: (order(a) if a[0]>=0 else 10*N,a)))}
    return [[d.get(a,-1) for a in r] for r in maps],len(d)

def geometry(P,grid):
    for (x,y),(a,b) in zip(P,P[1:]):
        w=y*a-x*b
        assert w>0
        yield w,(b*b*grid**2,-b*y*grid**2,y*y*grid**2),(a*a*grid**2,-a*x*grid**2,x*x*grid**2)

def boundary(points,grid):
    u=hull(points)
    assert u[0]==(0,grid) and u[-1][0]==grid
    return u+((grid,0),) if u[-1][1] else u

@lru_cache(500)
def packed(P,k,par,grid):
    tri,blocks=fan(k)
    maps,n=pattern(P,k,par,tri)
    out=[]
    for (w,s,r),d in zip(geometry(P,grid),maps):
        a=[]
        for i,j,x,y,z,b in blocks:
            l=d[i];h=d[j]
            if min(l,h)<0:continue
            if h<l:l,h=h,l
            a.append((l,h,x*s[0]+y*s[1]+z*s[2],x*r[0]+y*r[1]+z*r[2],b*w*w))
        out.append((w,a))
    return n,out

def fan_negative(P,grid,k,par,A,t):
    # Positive scaling A.num^2 * t.den * (2k+2)! * grid^2 / A.
    X=A.denominator**2*t.denominator
    Y=A.numerator**2*t.denominator
    T=t.numerator*A.numerator**2
    n,parts=packed(P,k,par,grid)
    H=[{i:n*len(parts)} for i in range(n)] # compensates every initial floor
    for w,a in parts:
        for i,j,x,y,b in a:
            H[i][j]=H[i].get(j,0)+(((X*x+Y*y-T*b)<<70)//w)
    return eigbound(H,True)
