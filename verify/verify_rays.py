"""Auxiliary sine interpolation tests, separate from the strip proof in main.tex, Section 3.

Uses rational half-angle parameters. This checks the vertex signs and inertia
recurrence, not the analytic packet limit or the geometric existence proof.
"""
from fractions import Fraction as F
from itertools import product


def test_chain(qs):
    # q=tan(alpha/2) in (0,1]. cos and sin are rational.
    cos = [(1-q*q)/(1+q*q) for q in qs]
    sin = [2*q/(1+q*q) for q in qs]
    d = [c/s for c,s in zip(cos,sin)]
    # det of negative of (3), in the optimized phases.
    prev2,prev = F(0),F(1)
    csum,ssum = cos[0],sin[0]
    prod = sin[0]
    for j in range(1,len(qs)):
        c,s = cos[j],sin[j]
        x,y=F(3+j,2+j),F(5-j,7)
        # a=x, b=(-cos + i*sin)*y
        mixed=2*x*y*s-d[j]*((x-c*y)**2+(s*y)**2)
        assert mixed==2*x*y/s-d[j]*(x*x+y*y)
        entry = (d[j-1]+d[j])*prev-prev2/sin[j-1]**2
        csum,ssum = csum*c-ssum*s,ssum*c+csum*s
        prod*=s
        assert entry*prod==ssum
        prev2,prev=prev,entry
    return prev


def verify():
    n=0
    for size in range(2,7):
        for qs in product([F(1,4),F(3,7),F(4,5),F(1)],repeat=size):
            test_chain(qs)
            n+=1
    assert test_chain([F(1)]*2)==0
    assert test_chain([F(3,5)]*3)<0
    return n

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    print('PASS reflection and continuant identities:', verify(),'chains')
