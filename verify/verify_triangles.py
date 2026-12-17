"""Rational arithmetic for the affine A2 triangles. No packages."""
from fractions import Fraction as F
from functools import lru_cache

@lru_cache(None)
def H(n):return sum(F(1,j) for j in range(1,n+1))

def estimate(w,z):
    return F(9,4)*w**3/H(w)*(1-F(z,3*(w+1)))

def improved(q,w,z,N=64):
    s=F(4,9*N)
    assert 3*w*(N+1)>=z
    for r in range(1,N+1):
        h=3*r*(r+w)
        assert h>z
        s+=F((w+2*r)**2,(q+h)*(h-z))
    return w*w/s

def verify():
    # n >= 144, using m < 2 sqrt(n).
    R=12
    assert F(9,2)*R/H(R*R)*(1-F(2*R+1,R*R+1))>(6+F(3,R))*(1+F(2,R)+F(4,R*R))
    result=[]
    for half in [False,True]:
        for n in range(1,R*R):
            for m in range(1,n+1-int(half)):
                if (n,m)==((2,1) if half else (1,1)):continue # flat-face first index
                l=2*n+m
                q=n*n+n*m+m*m
                m0=1+m%2
                assert l+1>=(3*m0+2 if half else m0+2)
                z=(2*l+1+3*m0*m0-3*m*m)//4
                if z<=0:continue
                if not (half and n-m==3):z=min(z,3*(m+1))
                assert z<3*(n+1)
                cost=estimate(n,z)+estimate(n+m,z)
                more=cost<=q*z
                if more:
                    cost=improved(q,n,z)+improved(q,n+m,z)
                    if not half and (n,m)==(2,1):cost+=improved(q,m,z)
                assert cost>q*z,(half,n,m,q,z,cost)
                result.append((half,n,m,q,z,more,cost-q*z))
    return result

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    checks=verify()
    print('PASS triangles:',len(checks),'rational cases and the large-index threshold')
    for x in checks:
        if x[-2]:print(' refined',x[:-2],'slack >',int(1.e6*float(x[-1]))/1.e6)
