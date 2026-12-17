"""Integer and rational parts of the comparison on ellipses.
This file checks the angular gaps used in the tail, the constants in the
ODE bounds, and the small focal distance disk comparison.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

GRID=1<<11                           # units per unit focal distance T
U=4*GRID**2                           # units per unit energy
STEP=U//4096
@lru_cache(None)
def angular(p,n,sine=False):
    """Bracket angular E_n(p/GRID) with integer endpoints in 1/U units.
    Fourier compression and a lower bound via the tail diagonal.
    """
    assert p>=0 and n>=int(sine)
    a=n%2 or 2*int(sine)
    k=(n-a)//2
    q=p*p                              # T^2 /4 times U
    first= (1 if not sine else -1)*q if a==1 else 0
    size=max(22,(p+GRID-1)//GRID+10,n+6)
    head=[j*j*U+2*q for j in range(a,a+2*size,2)]
    head[0]+=first
    tail=U*(a+2*size)**2
    off=q*q
    off0=off*(1+(a==0))
    def pair(e):
        # Negative count by sign changes, dropping zero minors. A last
        # zero of the sequence is not counted (strict negative index).
        assert e<tail
        r=1
        s=head[0]-e
        sg=1 if s>=0 else -1
        neg=int(sg<0)
        for i in range(1,len(head)):
            r,s=s,(head[i]-e)*s-(off0 if i==1 else off)*r
            if s and (s<0)!=(sg<0):
                neg+=1
                sg=-sg
        # Replace tail by its first squared frequency times identity.
        w=(tail-e)*s-off*r
        return neg,neg+int(bool(w) and (w<0)!=(sg<0))
    if not p:return (n*n*U,)*2
    lo=n*n*U
    hi=lo+(4*q//STEP+1)*STEP
    while hi>lo+STEP:
        e=lo+((hi-lo)//(2*STEP))*STEP
        if pair(e)[0]>k:hi=e
        else:lo=e
    assert pair(hi)[0]>k
    while pair(lo)[1]>k:
        lo-=STEP
    assert hi-lo<=2*STEP and lo>=0,(p,n,sine,lo,hi)
    return lo,hi

def angular_gaps():
    for i in range(30*8):
        a=i*GRID//8
        b=a+GRID//8
        j=3 if i<80 else 1
        for n in (0,1):
            l=angular(a,n+j)[0]
            h=angular(b,n)[1]
            z=l-h-7*U//2
            assert z>0 and (100*z)**2>206**2*h*U,(i,n,l,h)
    assert angular(10*GRID,4)[1]<90*U
    # IMS partition for T >= 30.
    assert 1-F(94,100)**2/6>F(85,100)
    assert (F(43,100)-F(43,100)**3/6)**2*30>5*F(85,100)
    assert (F(22,7)/F(102,100))**2<F(19,2)
    for n in (0,1):
        diff=((2*n+3)*F(85,100)-(2*n+1))*30-F(19,2)-F(7,2)
        assert diff>0 and diff**2>F(206,100)**2*(2*n+1)*30

def sqhi(x):
    m=10**8
    return F(isqrt(int(x*m*m))+1,m)
def sinlo(x):
    return x-x**3/6+x**5/120-x**7/5040
def coshi(x):
    return 1-x**2/2+x**4/24-x**6/720+x**8/40320
def check_constants():
    R=F
    # Thin end, T >= 36.
    assert 9*(1-R(1,864))**2*(1-R(1,36))>R(22,14)**2
    assert 1+R(1,144)-(1-R(1,36))/9<R(9,10)
    assert (R(1,10)+R(1,144))*100/144<R(28,100)**2
    assert (1-R(28,100)**2/2)**2>R(9,10)
    # In each row: z lower and upper, T lower, rho, two bounds
    # on delta, and an upper bound on asin(sqrt(rho)*cos(delta_high)).
    rows=[
        ('.6','4','30','.245','.244','1.031','.26'),
        ('.6','1','40','.27','.785','1.031','.272'),
        ('1','2','40','.4','.463','.786','.465'),
        ('2','4','50','.55','.244','.464','.728'),
        ('4','12','120','.65','.083','.245','1'),
    ]
    for i,row in enumerate(rows):
        a,b,t,r,l,h,w=map(F,row)
        assert 0<l<h<F(11,10) and a<b and 0<r<=F(4,5)
        assert b*(l-l**3/6+l**5/120)<1-l**2/2+l**4/24-l**6/720
        assert a*sinlo(h)>coshi(h)
        assert sinlo(w)**2>r*coshi(h)**2
        c=sqhi(1/(1-r))
        err=h*c**3/t
        if i==0:
            # T >= min(50 z,120). Minimum at one of the two ends.
            assert a*F('1.030')<1
            x=F('1.030')
            assert a*(x-x**3/6+x**5/120-x**7/5040+x**9/362880)<1-x**2/2+x**4/24-x**6/720+x**8/40320-x**10/3628800
            prod=min(x*(r*30-1),l*(r*120-1))
        else:
            prod=l*(r*t-1)
        assert prod/2>F(22,7)+err,(i,float(prod/2),float(err))
        assert h*c+w+err+c**3/(4*t)<F('1.57'),i
        assert (1-r)*t>1
    # Tail from infinity. Check estimates for two overlapping pairs.
    r=F(1,20)
    c=sqhi(1/(1-r))
    assert F(3,5)*coshi(F('.541'))<sinlo(F('.541'))
    assert F(5)*F('.6')/(1+F('.6')**2)/50<r and F(90,2500)<r
    assert 2*c<F('2.06') and c**3+2*c**5<F('3.5')
    assert 2*F('.541')*c+sqhi(r)*c+c**3/100+c**5/50<F('1.57')
    assert F(90,100)<2*F('.541')

def bessel_sign(n,p,M):
    # Normalized series n! J_n(x) / (x/2)^n, x=p/M.
    # Evaluate through the negative term m=111. The next term is positive.
    m=111
    val=1
    a=4*M*M
    b=p*p
    assert b<a*(m+1)*(m+1+n)
    for i in range(1,m+1):
        u=a*i*(i+n)
        val=val*u+(-b)**i
    assert val>0 or val*a*(m+1)*(m+1+n)+b**(m+1)<0
    return 1 if val>0 else -1

def disk():
    M=1<<10
    D=[];B=[];total=0
    # Up to 51, order >= 51 is excluded by the angular energy.
    for n in range(51):
        sign=1
        for x in range(2,51,2):
            y=min(x+2,51)
            if bessel_sign(n,y,1)==sign:continue
            l=x*M;h=y*M
            while h>l+1:
                m=(l+h)//2
                if bessel_sign(n,m,M)==sign:l=m
                else:h=m
            sign=-sign
            D.extend([h]*(1+(n>0)))
            if n:B.extend([l]*(1+(n>1)))
            total+=1
    D.sort();B.sort()
    assert 3**2+50**2<51**2
    assert len(D)>len(B)>20
    for k in range(21,len(B)+1):
        assert B[k-1]**2-D[k]**2>9*M**2,k
    return total,len(B)

def verify():
    angular_gaps()
    check_constants()
    zeros,count=disk()
    print('PASS ellipse estimates: 240 angular intervals, IMS tail, five WKB ranges, thin end,',zeros,'Bessel zeros through',count,'buckling levels.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
