"""Rational sign and aspect checks for SLAB.md. No floating-point special functions."""
from fractions import Fraction as F
from math import factorial


def trig(x, odd):
    # Taylor up to order 42. Remainder bounded by x^43/43!.
    v=sum((-1)**(j//2)*x**j/factorial(j) for j in range(odd,43,2))
    return v,x**43/factorial(43)


def sign_b(x):
    # (x-2) exp(x) - (x+2)
    e=sum(x**j/factorial(j) for j in range(42))
    r=x**42/factorial(42)/(1-x/43)
    return (x-2)*e-x-2,(x-2)*r


def sign_z(x):
    # x sin(x/2) + 2 cos(x/2)
    s,a=trig(x/2,1)
    c,b=trig(x/2,0)
    return x*s+2*c,x*a+2*b


def machin():
    def atan(x):
        s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
        return s,s+x**41/41
    a,b=atan(F(1,5))
    c,d=atan(F(1,239))
    return 16*a-4*d,16*b-4*c


def verify():
    p,q=machin()
    assert F('3.14159')<p<q<F('3.14160')
    assert p*p>F('9.8696')
    h=F(1,10**15)
    b,z=F('2.399357280515467'),F('5.596772091567774')
    assert 2<b<b+h<F('2.4')
    assert q<z<z+h<F('5.6')<2*p
    for f,x,sgn in ((sign_b,b,-1),(sign_b,b+h,1),(sign_z,z,1),(sign_z,z+h,-1)):
        v,e=f(x)
        assert sgn*v>e>=0
    t=b*b+z*z
    assert F('37.0807732045144')<t<(b+h)**2+(z+h)**2<F('37.0807732045146')<4*p*p
    lower_curvature = (1/(b+h)**2+1/(z+h)**2)/4
    upper_curvature = (1/b**2+1/z**2)/4
    assert F('0.051407170601894') < lower_curvature < upper_curvature < F('0.051407170601895')
    # w > (1/2.421252)^(2/3) with pi^2 (1+w)^3 < 2c.
    # Refine w by rational bisection, retaining the upper endpoint.
    lo,hi=F(0),F(1)
    R=F('2.421252')
    for _ in range(40):
        w=(lo+hi)/2
        if w**3*R**2>1:hi=w
        else:lo=w
    assert hi**3*R**2>1 and q*q*(1+hi)**3<t
    print('PASS slab: four root signs, constant interval and aspect threshold.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
