"""Sturm comparison on full parameter intervals for noncircular ellipses.

All integration enclosures here are integer Taylor polynomials plus an
a posteriori residual bound. There is no ODE or floating-point dependency.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from verify_ellipse_asymptotic import angular, GRID,U
V=1<<112
B=10
M=1<<B
GUARD=V>>28

def propagate(p,e,sine,top):
    """A C^1 piecewise polynomial approximation on [0,top].
    H(y) = T^2+y^2. Equation H f'' + y f' + (H-e/U)f=0.
    Integer coefficients represent the polynomial multiplied by V.
    """
    q=4*p*p
    assert 0<=e<=22*(U//GRID)*p
    assert 3*GRID<=p<=120*GRID and top<=54
    assert 2**26>3**16 and 22*F(22,7)/4<18
    assert F(11,4)**18<2**27
    f,g=(0,V) if sine else (V,0)
    out=[]
    error=0
    for y in range(top):
        h=q+y*y*U
        c=[0,0,f,g]     # c[n+2] is coefficient at degree n
        d=h-e
        z=y*U
        for n in range(150):
            r=z*((n+1)*(2*n+1)*c[n+3]+2*c[n+1])+(n*n*U+d)*c[n+2]+U*c[n]
            c.append((-r)//(h*(n+1)*(n+2)))
            if n>=15 and n%4==3 and max(map(abs,c[-4:]))<1<<36:break
        else:raise AssertionError((p,e,y))
        N=len(c)-3
        c.extend([0,0,0,0])
        # Each earlier residual coefficient is bounded by h*(n+1)*(n+2).
        error+=(N+1)**3
        for n in range(N-1,N+3):
            r=z*((n+1)*(2*n+1)*c[n+3]+2*c[n+1])+(n*n*U+d)*c[n+2]+U*c[n]
            error+=abs(r)//h+1
        a=c[2:N+3]
        out.append(a)
        f=sum(a)
        g=sum(i*x for i,x in enumerate(a))
    assert error<1<<56,(p,e,error)
    return out

def sample(poly,x):
    # Horner with floor. x is in units of 1/M.
    i=min(len(poly)-1,x>>B)
    z=x-(i<<B)
    assert 0<=z<=M
    f=g=0
    for a in reversed(poly[i]):
        g=f+((g*z)>>B)
        f=a+((f*z)>>B)
    return f,g

def roots(poly):
    # Distinct zeros are > 2 apart. No zero at y=0 is counted.
    sign=1
    result=[]
    for i in range(1,len(poly)+1):
        h=i*M
        f=sample(poly,h)[0]
        assert abs(f)>GUARD
        if sign*f>0:continue
        l=h-M
        while h>l+1:
            b=(l+h)//2
            t=sign*sample(poly,b)[0]
            if t>GUARD:l=b
            elif t< -GUARD:h=b
            else:break
        assert sign*sample(poly,l)[0]>GUARD and sign*sample(poly,h)[0]<-GUARD
        result.append((l,h))
        sign=-sign
    return result

def robin(poly,p,eh,sine,r):
    q=4*p*p
    def inside(x,sg):
        f,g=sample(poly,x)
        # Test R = X f_y/f > sqrt(E_upper + (X/y)^2 [sine]).
        # Only at points known to be after this zero and before the next.
        if sg*f<=GUARD or sg*g<=GUARD:return False
        h=q*M*M+U*x*x
        return (sg*g-GUARD)**2*h*x*x>(sg*f+GUARD)**2*(eh*x*x+(h if sine else 0))*M*M
    ends=[]
    for j,(_,a) in enumerate(r):
        b=r[j+1][0] if j+1<len(r) else len(poly)*M
        sg=-1 if j%2==0 else 1
        if not inside(a,sg):
            ends.append(0)
            continue
        if inside(b,sg):a=b
        while b>a+1:
            x=(a+b)//2
            if inside(x,sg):a=x
            else:b=x
        ends.append(a)
    return ends

@lru_cache(None)
def windows(p,n,sine,top):
    el,eh=angular(p,n,sine)
    left=propagate(p,eh,sine,top)
    right=propagate(p,el,sine,top)
    l=[h for _,h in roots(left)]
    r=robin(right,p,eh,sine,roots(right))
    return l,r

def covered(a,b,top,limit,pairs):
    # Variables here are x = sinh(mu); for display/interval comparison
    # use x scaled by M/GRID. Positions along the a ray are j/a etc.
    lower=max(F(3*M,b),F(M,12*GRID),
              F(65*M*GRID,b*(isqrt(b*b+65*GRID**2)+1)))
    upper=F(50*M,a) if top==52 else F(M,2*GRID) if top==27 else F(M,4*GRID)
    poss=[]
    for n in range(0,limit+1):
        for sine in (False,True):
            if sine and not n:continue
            pairs.add((a,n,sine,top))
            pairs.add((b,n,sine,top))
            l=windows(a,n,sine,top)[0]
            r=windows(b,n,sine,top)[1]
            for x,y in zip(l,r):
                if x*b<y*a:poss.append((x,y))
        # Union of closed intervals, including both endpoints of the slab.
        end=lower
        for x,y in sorted(poss):
            if x*end.denominator>end.numerator*a:break
            if y*end.denominator>end.numerator*b:end=F(y,b)
        if end>=upper:return True,n
    return False,end

def cover_slab(slab):
    start,top=slab
    pairs=set()
    rays=0; boxes=0;maxn=0
    def go(a,b,top):
        nonlocal rays,boxes,maxn
        rays+=1
        # Increase the number of modes only in the portions that need it.
        limit=4 if a<5*GRID else 6 if a<8*GRID else 9
        ok,last=covered(a,b,top,limit,pairs)
        if ok:
            boxes+=1
            maxn=max(maxn,last)
            return
        if b<=a+1:raise AssertionError((a,b,top,float(last),float(last*b/M)))
        m=(a+b)//2
        go(a,m,top)
        go(m,b,top)
    go(start*GRID,(start+1)*GRID,top)
    return boxes,rays,maxn,pairs

def verify(verbose=False,jobs=1):
    slabs=[(start,top) for low,high,top in [(3,40,52),(40,50,27),(50,120,32)] for start in range(low,high)]
    if jobs==1:
        results=map(cover_slab,slabs)
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            results=list(pool.map(cover_slab,slabs))
    boxes=rays=maxn=0
    pairs=set()
    for slab,(accepted,attempts,mode,keys) in zip(slabs,results):
        boxes+=accepted
        rays+=attempts
        maxn=max(maxn,mode)
        pairs.update(keys)
        if verbose:print(*slab,boxes,rays,maxn,len(pairs),flush=True)
    assert (boxes,rays,maxn,len(pairs))==(635,1153,9,7232)
    print('PASS radial ellipse cover:',boxes,'closed T intervals,',rays,'attempts, modes through',maxn,'with',len(pairs),'distinct pairs of polynomial integrations.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-v',action='store_true')
    parser.add_argument('--jobs',type=int,default=1)
    args=parser.parse_args()
    verify(args.v,args.jobs)
