"""Auxiliary rational Bessel zero enclosures and disk counts; see main.tex, Section 8.
The distinct disk comparison (9.9) is checked by verify_ellipse_asymptotic.py.
"""
from fractions import Fraction as F
from math import comb, factorial

S = 10**8
# Lower endpoints in 10^{-8} units, order n indexes the rows.
ROOTS = (
 (240482555,552007811,865372791),
 (383170597,701558666,1017346813),
 (513562230,841724414),
 (638016189,976102312),
 (758834243,1106470948),
 (877148381,),
 (993610952,),
 (1108637001,),
 (1222509226,),
)
def sign(n, x):
    """Sign of n! (2/x)^n J_n(x)."""
    assert 0 < x < 13
    w=x*x/4
    term=total=F(1)
    for i in range(1,54):
        term *= -w/(i*(i+n))
        total += term
    # From this point the alternating tail is smaller than its first term.
    err=abs(term)*w/(54*(54+n))
    assert abs(total)>err
    return 1 if total>0 else -1

def verify():
    levels = []
    # All normalized functions are strictly positive through x=2 by
    # the alternating series. Beyond 2 the phase speed is <= 17/16.
    # Thus consecutive zeros are more than 2.9 apart for all orders.
    step=F(29,10)
    assert step*F(17,16)<F(314,100)
    for n,brackets in enumerate(ROOTS):
        x=F(2); sig=1
        for a in brackets:
            l,h=F(a,S),F(a+1,S)
            assert x<l<h
            # insert intermediate sampling points until gap is below step
            while l-x>=step:
                x+=F(5,2)
                assert sign(n,x)==sig
            assert sign(n,l)==sig and sign(n,h)==-sig
            sig=-sig
            x=h
            levels.append((l,h,n))
        # Verify that there are no more roots below 10.
        while x<F(10):
            x=min(x+F(5,2),F(10))
            assert sign(n,x)==sig
    levels.sort()
    assert all(a[1]<b[0] for a,b in zip(levels,levels[1:]))
    assert F(ROOTS[-1][0],S)>10
    # First zeros increase strictly with the order.
    D=[]; B=[]
    for l,h,n in levels:
        if l>=10:break
        D.extend([(n,l,h)]*(1+(n>0)))
        if n>=1:B.extend([(n,l,h)]*(1+(n>1)))
    assert len(D)==21 and len(B)==16
    def degree(k):
        m=0
        while comb(m+2,2)<k:m+=1
        return m
    assert [k for k,(n,l,h) in enumerate(D,1) if n==degree(k) and l==F(ROOTS[n][0],S)]==[1,2,3,4,5,7,8,11,12,16,17]
    assert [k for k,(n,l,h) in enumerate(B,1) if n==degree(k)+1 and l==F(ROOTS[n][0],S)]==[1,2,3,4,5,7,8,11,12,16]
    # Sufficient inradius/diameter ratio.
    checks={2:'0.373052',4:'0.402469',7:'0.420393',8:'0.462261',
            12:'0.479808',14:'0.493288',16:'0.441395',18:'0.491190'}
    for k,b in checks.items():
        l=F(ROOTS[degree(k)+1][0],S)
        assert D[k][2]<2*l*F(b)
    a=F('0.422649')
    assert a<F(1,2) and 3*(1-a)**2>1
    assert all(F(checks[k])<a for k in [2,4,7])
    # Convex width corollary W/L >= 0.951 (k=2) or 0.980 (k=4).
    for k,r in ((2,'0.951'),(4,'0.980')):
        assert 3*(F(r)-F(checks[k]))**2>1 and F(r)>F(checks[k])
    print('PASS diameter moments: 16 Bessel roots, 21 Dirichlet and 16 buckling levels, eight inradius and two width criteria.')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
