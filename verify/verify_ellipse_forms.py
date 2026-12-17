"""Independent low-degree checks of the compressed matrix via z,zbar monomials."""
from fractions import Fraction as F
from math import factorial as fact, comb
from verify_ellipses import form,UNIT
from functools import lru_cache

def total(terms):
    out={}
    for v,f in terms:
        for p,c in f.items():out[p]=out.get(p,0)+c*v
    return {p:c for p,c in out.items() if c}

@lru_cache(None)
def zernike(n,m):
    p=(n+m)//2
    q=n-p
    return {(j-q,j-p):F((-1)**(n-j)*comb(n,j)*fact(j)**2,
                          fact(j-p)*fact(j-q)*fact(n))
            for j in range(max(p,q),n+1)}

def d(n,m):return total([(1,zernike(n,m)),(-1,zernike(n+2,m))])
def deriv(f,i):return {(p-int(i==0),q-int(i==1)):c*(p if i==0 else q)
                       for (p,q),c in f.items() if (p if i==0 else q)}

def lap(f,a):
    p=deriv(f,0);q=deriv(f,1)
    return total([(1-a,deriv(p,0)),(1-a,deriv(q,1)),(-2*(1+a),deriv(p,1))])

def dot(f,g):
    return sum(F(x*y,p+s+1) for (p,q),x in f.items() for (r,s),y in g.items() if p+s==q+r)
def mode(l,m,buck):
    if buck:return total([(F(1,2*(l+2)),d(l,m)),(-F(1,2*l),d(l-2,m))])
    return d(l-1,m)
def modes(buck,sig,start,stop):
    j=2 if buck else 1
    out=[]
    for l in range(j+start,stop,2):
        for m in range(start,l-j+1,2):
            if m==0 and sig<0:continue
            f=mode(l,m,buck)
            if m:f=total([(1,f),(sig,mode(l,-m,buck))])
            out.append((l,f))
    return out
def verify():
    cnt=0
    for a,t in [(F(1),F(25,2)),(F(1,4),F(159,8)),(F(25,144),F(16,3))]:
        for buck in [False,True]:
            for sig in [-1,1]:
                for start in [0,1]:
                    # Compare just the fully interior part of the finite matrix.
                    rows=modes(buck,sig,start,9)
                    G=form(a,t,buck,11,sig,start)
                    A=[lap(f,a) for l,f in rows]
                    for i,(l,f) in enumerate(rows):
                        for j in range(i,len(rows)):
                            h,g=rows[j]
                            if buck:v=dot(A[i],A[j])-t*dot(A[i],g)
                            else:v=dot(A[i],g)-t*dot(f,g)
                            assert F(v)*UNIT//1==G[i].get(j,0),(a,t,buck,sig,start,l,h,i,j,v)
                            cnt+=1
    print('PASS ellipse forms:',cnt,'rational matrix entries by direct monomial integration.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
