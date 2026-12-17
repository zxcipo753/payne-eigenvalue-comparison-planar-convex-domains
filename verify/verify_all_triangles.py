"""Rational verification of a factor 11/10 for index two on planar triangles.
Uses the counts and strip bound of main.tex (2.2) and (3.1). This auxiliary
triangle cover is not part of the general convex cover in Section 7.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
from math import gcd
from uncond_fan import fan
from verify_ellipses import eigbound
from verify_unconditional import P0,UNIT,check_table,rad_potential,TIME

def integer_lcm(a,b,c):
    d=a*b//gcd(a,b)
    return d*c//gcd(d,c)

DEG=8
CELLS=160
FACTOR=F(11,10)
SLAB=F(927,100)

@lru_cache(None)
def affine_forms(k):
    # (0,0),(2,0),(0,2) with barycenter as origin and grid unit 1/3.
    tri,blocks=fan(k)
    P=((-2,-2),(4,-2),(-2,4))
    indices={}
    def addr(m,i,j):
        if i*j>0:z=(m,i,j)
        elif i+j==0:z=(0,0,0)
        else:z=((m+int(j>0))%3,i+j,0)
        return indices.setdefault(z,len(indices))
    maps=[[addr(m,i,j) for i,j,h in tri] for m in range(3)]
    # First all internal unknowns, then radial sides, then the center.
    order={indices[z]:i for i,z in enumerate(sorted(indices,key=lambda z:(z[2]==0,z[1]==0,z)))}
    n=len(indices)
    assert n==3*(k-1)*(k-2)//2+3*(k-1)+1
    D={}
    for m,(x,y) in enumerate(P):
        a,b=P[(m+1)%3]
        assert x*b-y*a==12
        idx=[order[i] for i in maps[m]]
        assert len(set(idx))==len(tri)
        for d in range(k):
            assert maps[m][tri.index((0,d,k-d))]==maps[(m+1)%3][tri.index((d,0,k-d))]
        for i,j,h,r,s,w in blocks:
            u,v=sorted((idx[i],idx[j]))
            c=D.setdefault((u,v),[0,0,0,0])
            c[0]+=9*(h*b*b-r*b*y+s*y*y)
            c[1]+=9*(h*a*a-r*a*x+s*x*x)
            c[2]+=9*(-2*h*a*b+r*(a*y+x*b)-2*s*x*y)
            c[3]+=144*w
    return n,tuple((i,j,*row) for (i,j),row in D.items())

@lru_cache(4096)
def dirichlet(L,a,b,t):
    m=(a+b)/2;delta=(b-a)/2
    v=L*delta
    upper=1+v+v**2
    # Check both the diagonal minors and determinant of the shear bound
    # at either endpoint. The quadratic form is convex in the shear.
    assert upper>=1+v*v and (upper-1)*(upper-1-v*v)>=v*v
    z=t/(FACTOR*upper)
    d=F(1)/L**2+m*m
    scale=integer_lcm(d.denominator,m.denominator,z.denominator)
    A=d.numerator*(scale//d.denominator)
    B=m.numerator*(scale//m.denominator)
    C=z.numerator*(scale//z.denominator)
    n,D=affine_forms(DEG)
    H=[{} for i in range(n)]
    for i,j,x,y,v,w in D:
        H[i][j]=(x*A+y*scale-B*v-C*w)<<70
    return eigbound(H,True)>=3

def potential(tab,h,p):
    a,b=rad_potential(tab,0,h,p); c,d=rad_potential(tab,1,h,p)
    return (a,b) if a*d<=b*c else (c,d)

def sturm_data(tab,L,W,p,coef,boost):
    out=[]
    for w in W:
        num,den=potential(tab,w,p)
        c=coef+P0/(2*w**2) if boost else coef
        assert c>0
        out.append((num,den,c.numerator,c.denominator))
    return out,(2*L/len(W))**2

def count_under(data,level):
    # Upper bound on the strict negative index of the 1D shifted form.
    out,h=data
    cnt=0;prev=0
    for j,(num,den,e,f) in enumerate(out):
        # c=e/f, r=(V-level)*h^2/c, where h in this code is already squared.
        num=num*level.denominator-den*level.numerator
        den*=level.denominator
        r=num*h.numerator*f
        q=den*h.denominator*e
        D=P0.numerator*q+P0.denominator*r
        assert D>0
        deriv=(UNIT*e)//f
        mass=(UNIT*e*r*P0.numerator)//(6*D*f)
        a=deriv+2*mass;b=mass-deriv
        if j==0:prev=a
        else:
            piv=prev+a
            if piv==0:piv=-1
            if piv<0:cnt+=1
            prev=a+((-b*b)//piv)
    return cnt

def clamped(tab,R,a,b,t,wit):
    assert len(wit)==4 and all(type(g)==str for g in wit)
    x,y,z1,z2=map(F,wit)
    assert y>0 and z1<=z2
    # Max of the tent over normalized cell, apex parameter in [a,b].
    heights=[min(F(1),F(i+1,CELLS)/a if a else F(1),F(CELLS-i,CELLS)/(1-b))
             for i in range(CELLS)]
    widths=[R*F(CELLS-i,CELLS) for i in range(CELLS)]
    X=sturm_data(tab,R,heights,t+y,x,True)
    Y=sturm_data(tab,F(1),widths,t+x,y,False)
    assert count_under(X,z1)==0 and count_under(X,z2)<=1,(R,a,b,t,wit,'x')
    assert count_under(Y,-z2)==0 and count_under(Y,-z1)<=1,(R,a,b,t,wit,'y')

def verify(cert=None):
    root=Path(__file__).resolve().parent
    if cert is None:cert=json.loads((root/'triangle_second_cert.json').read_text())
    tab=json.loads((root/'unconditional_cert.json').read_text())['table']
    check_table(tab)
    def check(L,R,a,b,node):
        assert 1<=L<R<=6 and 0<=a<b<=F(1,2)
        assert type(node)==list
        if len(node)==3:
            q,p,r=node
            assert q in ('A','r')
            if q=='A':
                m=(L+R)/2
                u,v=check(L,m,a,b,p),check(m,R,a,b,r)
            else:
                m=(a+b)/2
                u,v=check(L,R,a,m,p),check(L,R,m,b,r)
            return tuple(i+j for i,j in zip(u,v))
        assert len(node)==2
        tau,wit=node
        assert type(tau)==int and tau>0
        t=F(tau,TIME)
        assert dirichlet(L,a,b,t),(L,R,a,b,t)
        if t<=SLAB:return 1,0
        clamped(tab,R,a,b,t,wit)
        return 0,1
    n,k=check(F(1),F(6),F(0),F(1,2),cert)
    for j in range(64):
        assert dirichlet(F(6),F(j,128),F(j+1,128),SLAB),j
    print('PASS all triangles: factor 11/10 at index two,',k,'cellwise proofs,',n,'slab leaves, 64 terminal intervals.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
