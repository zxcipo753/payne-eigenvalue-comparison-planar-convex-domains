"""Exact rejection of a stronger comparison. See POINTED.md.

Uses Python integers and fractions only. The continuous spectral conclusion also
requires the basis and elementary operator bounds in the accompanying proof.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
import sys
co=F(19,20)
@lru_cache(maxsize=32)
def indices(N,k=1,min_q=0):
    return [(i,n-i) for n in range(N+1) for i in range(n-min_q+1) if (2*i-n-k)%5==0]
def add(d,k,x):
    if x:d[k]=d.get(k,0)+x
def z(f,bar=False):
    out={}
    def save(i,j,c):
        add(out,(j,i) if bar else (i,j),c)
    for (i,j),x in f.items():
        if bar:i,j=j,i
        v=F(x,i+j+1)
        save(i+1,j,(i+1)*v)
        if j:save(i,j-1,j*v)
    return out
def mul(f,bar=False):
    g=f.copy()
    for i in range(5):g=z(g,bar)
    out=f.copy()
    for k,v in g.items():add(out,k,v*co)
    return out
def dot(a,b):
    return sum(F(x*b[i,j],i+j+1) for (i,j),x in a.items() if (i,j) in b)
def delta(i,j):
    return {(i,j):1,(i+1,j+1):-1}
def en(k):
    return 4*(sum(k)+2)
def mvec(a):
    f={}
    for (i,j),v in a.items():
        add(f,(i,j),v);add(f,(i+1,j+1),-v)
    return mul(f)
def energy(a,b):
    return sum(x*b.get(k,0)*en(k) for k,x in a.items())
def kinetic(a):
    return energy(a,a)
def inv(g):
    # Coefficients of the solution to the ordinary Poisson problem.
    u={}
    for (i,j),x in g.items():
        v=F(x,i+j+1)
        add(u,(i,j),v/en((i,j)))
        if i*j:add(u,(i-1,j-1),-v/en((i-1,j-1)))
    return u
def inertia(mat):
    # Positive row denominator clearing + fraction-free elimination.
    m=len(mat)
    a=[]
    for row in mat:
        s=1
        for r in row:s*=r.denominator//gcd(s,r.denominator)
        a.append([r.numerator*(s//r.denominator) for r in row])
    signs=0;prev=1
    for k in range(m):
        p=a[k][k]
        assert p!=0
        signs+=int(p*prev<0)
        for i in range(k+1,m):
            for j in range(k+1,m):
                num=p*a[i][j]-a[i][k]*a[k][j]
                q,r=divmod(num,prev)
                assert r==0
                a[i][j]=q
        prev=p
    return signs
@lru_cache(maxsize=12)
def mats(N,k):
    I=indices(N,k)
    B=[mul(delta(*e)) for e in I]
    return I,[[dot(a,b) for a in B] for b in B]
def dircount(N,k,t,lower_form=True):
    I,M=mats(N,k)
    a=F(t)*(1+co)**2
    cross=a/((N-10)*(N+2))
    assert a<(N+2)**2
    penalty=cross**2/(1-a/(N+2)**2) if lower_form else F(0)
    H=[[-t*v for v in row] for row in M]
    for i,e in enumerate(I):
        H[i][i]+=en(e)*((1-penalty) if sum(e)>=N-11 else 1)
    return inertia(H)
def load(x,N,l=0):
    I=indices(N,1,l)
    assert len(x)==len(I)
    return dict(zip(I,[F(t,10**12) for t in x]))
eig = [274329723500, -63716651186, 19236610770, 6456480883, -4961382470, 11048784286, -1060681342, -641260198, -4698278924, 605249548, -241052586, 103330721, 464204033, -298344776, -23336297, 275236097, -14268984, -37582660, 32489356, 5911619, -157499561, 11442521, 2285789, 2645764, 1524276, 1023071, 28555331, -7235936, 631754, 850540, 4391154, -163801, 53565, -1849287, 1557647, 59668, 121731, -2997587, 145621, 44029, 34750, 125759, -103760, -4433, -3723, 771704, -106461, -1489, 405, 729, 48429, -1490, -790, -1596, -85538]
v = [-93283057887, 319693582966, -1871190153745, -978452977479, 1083582731394, 490485599674, -785072156635, 49046076517, -241232825168, -26883039310, 189806974211, -170390990132, 84326738516, 11014530410, 98650951694, 57135067425, -4870420572, -150526014591, 0, -2191311369, -27892211766]
w = [-1621712999460, 611338250392, 716460285084, -755853010918, 18712721651, -231271400157, -669077487357, -218760084844, 12205049154, -68320951894, 110172532845, 656749462645, 3263229064, -12954598546, -8108144230, 183951937636, 953993785, -47489574768, 0, -758144546, 1368469003]
def fix(v):
    I=list(v)
    # Rational row reduction of the clamping moment matrix.
    test=[mul({(0,j):1}) for j in range(4,20,5)]
    H=[[F(g.get(i,0),sum(i)+1) for i in I] for g in test]
    piv=[]
    for r in range(len(H)):
        c=max(range(len(I)),key=lambda k:abs(H[r][k]))
        assert H[r][c]!=0
        piv.append(c)
        H[r]=[x/H[r][c] for x in H[r]]
        for l in range(len(H)):
            if r!=l:
                H[l]=[x-H[l][c]*y for x,y in zip(H[l],H[r])]
    for i,l in enumerate(piv):
        v[I[l]]=-sum(h*v[j] for h,j in zip(H[i],I) if j!=I[l])
    g=mul(v,True)
    assert all((p*q!=0) or val==0 for (p,q),val in g.items())
    return v,inv(g)
def tests(verbose=False):
    h=load(eig,22)
    theta=F(70608524913,10**12)
    Kh=inv(mul(mvec(h),True))
    for j,x in h.items():add(Kh,j,-theta*x)
    a,u=fix(load(v,14,1)); b,y=fix(load(w,14,1))
    if verbose:
        print('orienting vector: norm squared and residual squared',float(kinetic(h)),float(kinetic(Kh)))
        for f,t in ((a,u),(b,y)):
            print('norm, energy, rq, overlap',float(dot(f,f)),float(kinetic(t)),float(dot(f,f)/kinetic(t)),float(energy(t,h)))
    assert F(999,1000)<kinetic(h)<F(1001,1000)
    assert kinetic(Kh)<F(1,10**14)
    assert theta-F(1,40)>F(4,100)
    assert abs(energy(u,h))<F(1,10**5)
    assert abs(energy(y,h))>F(1,10)
    assert kinetic(u)<1 and kinetic(y)<1
    assert dot(a,a)<2 and dot(b,b)<2
    t=F(115,2)
    assert dot(a,a)-t*kinetic(u)<-F(1,150)
    D=F(1,5000)
    assert (F(1,10**5)+F(1,400000))/(F(1,10)-F(1,400000))<D
    assert dot(a,a)-t*kinetic(u)+2*D*abs(dot(a,b)-t*energy(u,y))+D**2*dot(b,b)<0
def bcount(N,c,t,upper=True):
    I=indices(N,c,1)
    g=[mul({i:1},True) for i in I]
    L=[inv(x) for x in g]
    H=[[-t*energy(a,b) for b in L] for a in L]
    a=t*(1+co)**2
    if upper:
        cross=a/((N-17)*(N-5))
        assert a<(N-5)**2
        penalty=cross**2/(1-a/(N-5)**2)
    else:penalty=F(0)
    for j,e in enumerate(I):
        H[j][j]+=F((1-penalty) if sum(e)>=N-11 else 1,sum(e)+1)
    for m in range(1,N+1+(-5 if upper else 5)):
        if (m+c)%5:continue
        h=mul({(0,m):1})
        line={l:F(h[e],sum(e)+1) for l,e in enumerate(I) if h.get(e,0)}
        if not line:continue
        if upper:
            for i,x in line.items():
                for j,y in line.items():H[i][j]+=10000*x*y
        else:
            a=len(H)
            for i in range(a):H[i].append(line.get(i,F(0)))
            H.append([line.get(i,F(0)) for i in range(a+1)])
    # saddle LDL may have a zero pivot if redundant lines
    return inertia(H)-(len(H)-len(I))
def verify(verbose=False):
    tests(verbose)
    for t,target in ((40,[2,1,2]),(F(115,2),[2,2,2])):
        lower=[dircount(16,k,t,False) for k in range(3)]
        upper=[dircount(25,k,t,True) for k in range(3)]
        if verbose:print(t,lower,upper)
        assert lower==target==upper
    D=[dircount(16,k,58,False) for k in range(3)]
    assert D[0]+2*sum(D[1:])>=12
    lo=[bcount(14,k,58,False) for k in range(3)]
    hi=[bcount(31,k,58,True) for k in range(3)]
    assert lo==hi==[2,1,1]
    if verbose:print('58: Dirichlet lower, buckling lower and upper',D,lo,hi)
    return True
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify(True)
    print('PASS exact sector counts, residual, clamping and strict trial sign')
