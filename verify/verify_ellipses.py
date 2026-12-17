"""One-sided exact inertia bounds for main.tex, Sections 4 and 9.1, equation (4.1).
All matrix comparisons are over integers, with Loewner-ordered rounding.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json

UNIT=1<<88
def eigbound(H,upper):
    """Return n_-(H') of a nonsingular H' above/below H, respectively.
    Input is a list of scaled integer upper-triangular row dictionaries.
    Initial errors are < 1 per nonzero entry. In each Schur step use a
    diagonal shift to absorb the new rounding errors only.
    """
    n=len(H); result=0
    sign=1 if upper else -1
    for i in range(n):H[i][i]=H[i].get(i,0)+sign*n
    for i,h in enumerate(H):
        p=h.pop(i)
        if p==0:p=sign
        if p<0:result+=1
        # floor here and in the matrix initialization. Each changed entry
        # has absolute error < 1 in scaled units.
        cols=sorted(j for j,x in h.items() if x)
        s=sign*len(cols)
        for a,j in enumerate(cols):
            z=H[j]; x=h[j]
            for k in cols[a:]:
                z[k]=z.get(k,0)-x*h[k]//p
            z[j]+=s
        H[i]=None
    return result

def coeffs(a,buck,energy):
    g=(a-1)/4
    f=(a+1)/2
    if buck and energy:return (f*f+2*g*g,2*f*g,g*g)
    if buck or energy:return (f,g)
    return (F(1),)
def form(a,t,buck,stop,sig,start):
    j=2 if buck else 1
    A=coeffs(a,buck,True)
    B=coeffs(a,buck,False)
    ranges={}
    n=0
    for l in range(j+start,stop,2):
        low=start if start or sig==1 else 2
        ranges[l]=(n,low,l-j)
        n+=max(0,(l-j-low)//2+1)
    M=[{} for i in range(n)]
    # Each entry before compression into the cosine and sine spaces is
    # a function of the unsigned angular frequency difference.
    for l,(i,lo,hi) in ranges.items():
        for h in [l,l+2]:
            if h not in ranges:continue
            c=F(1,l)+F(1+(buck and h+2>=stop),l+2) if h==l else -F(1,h)
            w=[(4*(l+1)*x if h==l else F(0))-
               (t*c*B[r] if r<len(B) else F(0)) for r,x in enumerate(A)]
            # The only anti-diagonal couplings have m+m' <= 2*(len(w)-1).
            width=len(w)-1
            lookup={}
            ii,lof,hif=ranges[h]
            for m in range(lo,hi+1,2):
                u=i+(m-lo)//2
                for b in range(max(lof,m if h==l else m-2*width),
                               min(hif,m+2*width)+1,2):
                    v=ii+(b-lof)//2
                    assert v>=u
                    r=abs(m-b)//2
                    y=(m+b)//2 if b*m else width+1
                    factor=1 if m==0 and b==0 else 2
                    key=(r,y if y<=width else -1,factor)
                    if key not in lookup:
                        val=UNIT*factor*(w[r]+(sig*w[y] if y<=width else 0))
                        lookup[key]=val.numerator//val.denominator
                    M[u][v]=lookup[key]
    return M

def count(axis,t,buck,stop):
    a=F(1)/axis**2
    if buck:assert a*stop*(stop+2)>t
    return sum(eigbound(form(a,t,buck,stop,sig,start),not buck)
               for sig in [-1,1] for start in [0,1])
def verify(verbose=False):
    cases=json.loads(Path(__file__).with_name('ellipse_cert.json').read_text())
    assert set(map(int,cases))=={2,*range(4,21)}
    # All Dirichlet tests at an aspect A are also valid upper bounds
    # for larger aspect. Compare two ellipses by inclusion.
    factors=dict(zip([2,*range(4,21)],
         [117,122,118,116,129,115,121,121,112,108,119,120,114,115,108,118,110,116]))
    total=0;maxN=0
    for k0,item in cases.items():
        k=int(k0);r=F(item['bound']);assert r==F(factors[k],100)
        x=F(1)
        for right,t,L,M in item['rows']:
            y=F(right);u=F(t)
            assert 1<=x<y and u>0 and L>=3 and M>=3
            d=count(x,u/r,False,L);b=count(y,u,True,M)
            assert d>=k+1 and b<k,(k,x,y,u,d,b)
            x=y;total+=1;maxN=max(maxN,L,M)
        # Long end from a Dirichlet trial and the infinite strip bound.
        tail=item['tail']
        if tail:
            assert count(x,F('9.27')/r,False,tail)>=k+1
        else:
            assert F('3.14160')**2/4*(1+(k+1)/x)**2*r<F('9.27')
        if verbose:print('k',k,'bound',float(r),'rows',len(item['rows']),
                         'final aspect',float(x),'tail degree',tail,flush=True)
    print('PASS ellipses:',len(cases),'indices,',total,'compact intervals and all remaining aspects, cutoff at most',maxN)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    import sys
    verify('-v' in sys.argv)
