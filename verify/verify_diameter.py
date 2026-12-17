"""Auxiliary Bessel determinant tests, not used in the diameter criterion of main.tex, Section 7.2."""
from fractions import Fraction as F
from math import factorial,comb

LOW=F(267387,100000)
HIGH=F(2673871,1000000)
X=F(11,5)
N=14
ERR=F(1,10**9)
def series(j):
    # Taylor polynomials for J_0(x), x J_1(x) in powers of x.
    c=[F(0)]*(2*N+1)
    for i in range(j,N+1):
        c[2*i]=F((-1)**(i-j)*(1+j),4**i*factorial(i)*factorial(i-j))
    return c

def affine(p,a,b):
    # p(a+b t).
    A=[a**i for i in range(len(p))]
    return [b**j*sum(f*comb(i,j)*A[i-j] for i,f in enumerate(p) if i>=j and f) for j in range(len(p))]

def multiply(p,q):
    v=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        if a:
            for j,b in enumerate(q):
                if b:v[i+j]+=a*b
    return v

def basis(p):
    # power coefficients -> Bernstein coefficients, degree len(p)-1, on [0,1].
    n=len(p)-1
    return [sum(p[i]*F(comb(j,i),comb(n,i)) for i in range(j+1) if p[i]) for j in range(n+1)]

def halves(t):
    left=[];right=[]
    while t:
        left.append(t[0]);right.append(t[-1])
        t=[(a+b)/2 for a,b in zip(t,t[1:])]
    return left,right[::-1]

def lower(t,budget=8):
    bound=min(t)
    if bound>ERR:
        return bound,1
    assert budget>0, 'unresolved polynomial bound'
    a,b=halves(t)
    c,i=lower(a,budget-1)
    d,j=lower(b,budget-1)
    return min(c,d),i+j

def ev(p,x):
    ans=F(0)
    for c in reversed(p):
        ans=c+x*ans
    return ans

def verify():
    # Truncation on 0 <= x <= X + HIGH, x^2/4 < 6.
    assert (X+HIGH)**2<24
    e0=F(6**(N+1),factorial(N+1)**2)
    e1=2*(N+1)*e0
    assert 2*(5*e0+e1+e0*e1)<ERR
    assert LOW>0 and F(5,3)+LOW<F(87,20)
    assert F(3,2)*F(314,100)-F(87,20)>F(20,87)
    for a,ratio,kappa in [(F(5,3),F(1,2),F(0)),(X,F(41,100),F(1,4))]:
        b=a+LOW
        assert LOW**2<4*a*b*ratio**2
        assert LOW+ratio-ratio**3/3+ratio**5/5+kappa*(1/a-1/b)<F(314,100)
    p,q=series(0),series(1)
    P,Q=affine(p,F(0),X),affine(q,F(0),X)
    R,S=affine(p,LOW,X),affine(q,LOW,X)
    det=[a-b for a,b in zip(multiply(P,S),multiply(Q,R))]
    cert=[lower(basis(w)) for w in (P,[-r for r in R],det)]
    # A strict sign change, for the accompanying upper bound only.
    a=F(175622,100000)
    b=a+HIGH
    assert ev(p,a)*ev(q,b)-ev(q,a)*ev(p,b)<-ERR
    assert ev(p,b)<-ERR
    assert F(285983,10000)<4*LOW**2<4*HIGH**2<F(285984,10000)
    return cert

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    print('PASS diameter lemma. Bernstein lower certificates (approximate display only)')
    for name,(margin,cells) in zip(('J0(a)','-J0(a+h)','determinant'),verify()):
        print(' ',name,':',cells,'intervals, minimum Taylor polynomial coefficient',float(margin))
    print('Scalar squared constant enclosed by',4*LOW**2,'and',4*HIGH**2)
