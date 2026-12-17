"""Exact rational finite arithmetic for BOXES.md. Python 3.8+, no packages."""
from fractions import Fraction as F
from functools import lru_cache

@lru_cache(None)
def p(n):
    return 2*(n+1)/sum(F(1,2*j+1) for j in range(n+1))

def verify():
    # For n >= 14, p(n)/sqrt(n+1) increases, 1+2/n+2/n^2 decreases.
    assert p(14)**2/15 > 8*(1+F(2,14)+F(2,14**2))**2
    checks=[]
    for n in range(1,14):
        # m >= 9: (2m+1)/(m(m+2)) <= 19/99.
        assert (n*n+2*n+2)*(2*n+1)*F(19,99) < n*n*p(n)
        for m in range(1,9):
            x=min(F(1),F(2*n+1,m*(m+2)))
            z=(2*m+1)*x
            assert z<=p(n)
            diff=n*n*p(n)+x*x*m*m*p(m)-(n*n+x*m*m)*z
            assert diff>=0 and ((diff==0)==(n==m==1))
            checks.append((n,m,p(n)-z,diff))
    return checks

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    out=verify()
    print('PASS rational box lemma: 1 large-n threshold, 13 large-m thresholds,',len(out),'small pairs')
    print('Minimum positive pair slack:',min((diff,n,m) for n,m,_,diff in out if diff>0))
