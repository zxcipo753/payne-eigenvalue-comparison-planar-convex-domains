"""Auxiliary ball variation tests, separate from the radial argument in main.tex, Section 8.

The proof is analytic. These regression tests do not verify shape differentiation,
Bessel values, or an unbounded family of parameters.
"""
from fractions import Fraction as F
from functools import lru_cache
def lam(m,n):return n*(n+m)
def times(m,A):
    out={}
    for j,v in A.items():
        down=F(j,2*j+m)
        for a,z in [(j-1,down),(j+1,1-down)]:
            if z:out[a]=out.get(a,F(0))+z*v
    return out
@lru_cache(2000)
def weights(m,l,p):
    # Z_l * Z_p by three-term recurrence in l.
    if l==0:return {p:F(1)}
    if l==1:return times(m,{p:F(1)})
    A=weights(m,l-2,p)
    B=times(m,weights(m,l-1,p))
    b=F(l-1,2*l-2+m)
    return {j:(B.get(j,0)-b*A.get(j,0))/(1-b) for j in set(A)|set(B)
            if B.get(j,0)!=b*A.get(j,0)}
def step(m,l,p):
    W=weights(m,l,p)
    V=weights(m,l+1,p)
    assert all(v>0 for v in W.values()) and sum(W.values())==1
    assert set(W)==set(range(abs(l-p),l+p+1,2))
    assert sum(w*lam(m,j) for j,w in W.items())==lam(m,l)+lam(m,p)
    target={}
    for j,w in W.items():
        c=w*F(lam(m,p)-lam(m,l-j),2*(l+m)*(2*j+m))
        assert c>=0 and (j>0 or c==0)
        for ix,x in ((j-1,c),(j+1,w-c)):
            if x:target[ix]=target.get(ix,F(0))+x
    assert {j:a for j,a in target.items() if a}==V
    if (p%2 and p>=3) or p>2*(l+1):
        q=W.get(l+1,F(0))
        mean=sum(w*(j-l) for j,w in W.items())
        bound=F(m,2*l+m)*(p-q*F((p+1)*(2*l+m-p+1),2*(l+m)))
        lower=mean-q*F((p+1)*(p+m-1),2*(l+m))
        assert lower>=bound
        if l<=m+3:assert bound>0
def check_trial(d):
    y=F((3*d+4)**2+35,4)
    def v(i,j):
        x=d+2*i+2*j
        a=F(1,x)-F(2,x+2)+F(1,x+4)
        b=4*(F(i*j,x-2)-F(i*(j+1)+j*(i+1),x)+F((i+1)*(j+1),x+2))
        return y*a-b
    assert v(0,0)==F(2*(7*d*d+16*d+51),d*(d+2)*(d+4))
    denom=d*(d+2)**2*(d+4)**2*(d+6)**2*(d+8)
    x=d-3
    det=1840*x**4+22336*x**3+102976*x**2+177408*x+27648
    assert v(0,0)*v(1,1)-v(0,1)**2==F(det,denom)
def verify():
    tally=0
    for d in [3,4,5,6,7,11,18,29,49,100,500,1000,10000]:
        check_trial(d)
        for p in range(1,25):
            for l in range(0,9):
                step(d-2,l,p)
                tally+=1
    return tally
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    print('PASS exact angular identities:',verify(),'cases and 13 radial trial matrices')
