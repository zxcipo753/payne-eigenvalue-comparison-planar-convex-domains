"""Planar convex domains with perpendicular symmetry axes, second index.
The comparison uses a branching certificate for shape inclusion. Only
integer/rational comparisons enter verification.
"""
import json
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from uncond_fan import boundary,fan_negative

# pi^2 in [PL,PH]/PD, using the usual Machin arctangent bounds.
PD=10**12
PL=9869604401089
PH=PL+1
P0=F(98696,10000)
TAB=1000
LEFT=-120
RIGHT=320
TIME=10**5
GRID=128
N=48
UNIT=1<<70
def pi_bounds():
    def atan(x):
        y=F(1,x)
        l=sum((-1)**i*y**(2*i+1)/(2*i+1) for i in range(16))
        return l,l+y**33/33
    a,b=atan(5)
    c,d=atan(239)
    assert P0<F(PL,PD)<(16*a-4*d)**2<(16*b-4*c)**2<F(PH,PD)

def table_ok(par,p,g,n=220):
    # Form weight d_m >= D_m/(16*PD^2), frequency m*pi/2.
    # d is diagonal in the sine basis, the derivative trace removes
    # the vector of signed m's. We test this one constraint.
    t=16*PD**2
    neg=None
    s=0
    for j in range(n):
        m=2*j+1+par
        w=m*m
        D=(PL*w)**2-4*PD*(PH if p>=0 else PL)*w*p-g*(t//TAB)
        if D<=0:
            if neg is not None:return False
            neg=(D,w)
        else:
            s+=((t*w)<<72)//D+1
    m=2*n+1+par
    d=(PL*m*m)**2-4*PD*PH*m*m*max(0,p)-max(0,g)*(t//TAB)
    if d<=0:return False
    if neg is None:return True
    # For k>=m the weight D_k/k^4 is at least d/m^4.
    # sum_{k=m,m+2,...} k^(-2) <= 1/(2(m-1)).
    s+=((t*m**4)<<72)//(2*(m-1)*d)+1
    return -neg[0]*s<=(t*neg[1])<<72

def check_table(tab):
    pi_bounds()
    assert len(tab)==2
    for r in [0,1]:
        assert len(tab[r])==RIGHT-LEFT+1
        for j,w in enumerate(tab[r]):
            assert type(w)==int and table_ok(r,j+LEFT,w),(r,j+LEFT,w)
        assert all(x>=y for x,y in zip(tab[r],tab[r][1:]))

def width_bounds(P,Q,N):
    # At each forbidden point (x,y) some supporting inequality
    # v<=y+s(x-u) holds, with s confined by all included points.
    lo=[F(1)]*N
    for x,y in Q:
        assert 0<x<GRID and 0<y<GRID
        left=F(0);right=None
        for a,b in P:
            if a==x:
                if b>y:return None
            elif a<x:left=max(left,F(b-y,x-a))
            else:
                num=F(y-b,a-x)
                if right is None or num<right:right=num
        if left>right:return None
        for j in range(N):
            r=x*N-j*GRID
            g=right if r>=0 else left
            val=F(y*N*g.denominator+g.numerator*r,GRID*N*g.denominator)
            if val<lo[j]:lo[j]=val
    assert all(0<t<=1 for t in lo)
    return lo

def rad_potential(tab,par,w,p):
    # raw integer numerator, positive denominator
    u=w.numerator**2
    v=w.denominator**2
    a=p.numerator*u
    b=p.denominator*v
    if a<=LEFT*b:return tab[par][0]*v*v,TAB*u*u
    assert a<RIGHT*b
    j,r=divmod(a,b)
    x=tab[par][j-LEFT];y=tab[par][j+1-LEFT]
    return (x*(b-r)+y*r)*v*v,TAB*u*u*b

def sturm(tab,widths,srcpar,srcL,p,par,L,c,level):
    # Cellwise Dirichlet test for the lower comparison operator.
    if c:factor=L**2/(len(widths)**2*c)
    prev=0
    for j,w in enumerate(widths):
        num,den=rad_potential(tab,srcpar,srcL*w,p)
        num=num*level.denominator-den*level.numerator
        den*=level.denominator
        if c==0:
            if num<0:return False
            continue
        r=num*factor.numerator
        q=den*factor.denominator
        d=q*P0.numerator+r*P0.denominator
        if d<=0:return False
        # Lower form, compensation by rounding a positive mass matrix down.
        u=(UNIT*r*P0.numerator)//(6*d)
        a=UNIT+2*u;b=u-UNIT
        if j==0 and par:prev=a
        else:
            piv=prev+a
            if piv<=0:return False
            prev=a+((-b*b)//piv)
    return True

def lower(tab,uv,A,t,axis,witness):
    # axis=0 odd x, even y. axis=1 even x, odd y.
    if not witness:
        if not axis:return False
        # Clamped odd y has bending/gradient >= 20 on (-1,1).
        # Verified separately below. Even x gives >= pi^2/A^2.
        return min(F(20),2*P0+P0/A**2)>=t
    c1,c2,z=map(F,witness)
    assert min(c1,c2)>=0
    a=P0/(4 if axis else 1)/A**2
    b=P0/(1 if axis else 4)
    V,U=uv
    return (sturm(tab,V,axis,F(1),t-2*a+c2,1-axis,A,c1,z)
       and sturm(tab,U,1-axis,A,t-2*b+c1,axis,F(1),c2,2*a*b-z))

def test_odd_one():
    # d_m=lambda_m(lambda_m-20) for the clamped odd problem.
    assert table_ok(1,20,0)
    # For even v, v' has zero trace at 0 and 1, giving the corresponding
    # lower bound pi^2 by Dirichlet Poincare on [0,1].

@lru_cache(12000)
def fan_three(P,L,t):
    return sum(fan_negative(P,GRID,5,par,L,t) for par in (0,1,2))>=3

def verify(cert=None,verbose=False):
    if cert is None:cert=json.loads(Path(__file__).with_name('unconditional_cert.json').read_text())
    tab=cert['table']
    check_table(tab)
    test_odd_one()
    root=((0,GRID),(GRID,0))
    def walk(P,Q,L,R,part,depth=0):
        if part is None:
            assert width_bounds(P,Q,1) is None or width_bounds(
                   [(y,x) for x,y in P],[(y,x) for x,y in Q],1) is None
            return (0,1,depth)
        assert type(part)==list and len(part) in (3,4)
        if len(part)==4:
            x,y,Y,N0=part
            assert type(x)==type(y)==int and 0<x<GRID and 0<y<GRID
            a,b,c=walk(boundary(P+((x,y),),GRID),Q,L,R,Y,depth+1)
            d,e,f=walk(P,Q+((x,y),),L,R,N0,depth+1)
            return a+d,b+e,max(c,f)
        tau,p,q=part
        assert type(tau)==int and tau>0
        t=F(tau,TIME)
        assert fan_three(P,L,t),(P,L,R,t)
        if t>F(927,100):
            V=width_bounds(P,Q,N)
            U=width_bounds([(y,x) for x,y in P],[(y,x) for x,y in Q],N)
            assert V and U
            for axis,w in enumerate([p,q]):
                assert type(w)==list and len(w) in (0,3) and all(type(s)==str for s in w)
                assert lower(tab,(V,U),R,t,axis,w),(P,Q,L,R,t,axis,w)
        return 1,0,depth

    L=F(1);good=0;discard=0;maxdepth=0
    for right,tree in cert['cases']:
        R=F(right)
        assert 1<=L<R
        a,b,c=walk(root,(),L,R,tree)
        good+=a;discard+=b;maxdepth=max(c,maxdepth)
        if verbose:print('interval',L,R,'leaves',a,'discarded',b,'depth',c,flush=True)
        L=R
    # At and beyond L the inscribed rhombus alone suffices by SLAB.md.
    assert fan_three(root,L,F(927,100)),L
    print('PASS two-axis convex, second index:',len(cert['cases']),'aspect intervals through',L,'then slab,',
          good,'shape leaves,',discard,'excluded, max depth',maxdepth)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    import sys
    verify(verbose='-v' in sys.argv)
