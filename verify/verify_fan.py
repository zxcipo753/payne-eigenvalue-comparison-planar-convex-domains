"""Independent polynomial integration of the fan matrices and trace checks."""
from fractions import Fraction as F
from math import factorial as fac,comb
from uncond_fan import fan,pattern,packed,geometry,boundary
from functools import lru_cache

def expand(i,j,h):
    return {(i+r,j+s):(-1)**(r+s)*comb(h,r+s)*comb(r+s,r)
            for r in range(h+1) for s in range(h+1-r)}

def diff(p,x,y):
    z={}
    for (r,s),b in p.items():
        if r:z[r-1,s]=z.get((r-1,s),0)+r*x*b
        if s:z[r,s-1]=z.get((r,s-1),0)+s*y*b
    return z

@lru_cache(None)
def mon(i,j):return F(fac(i)*fac(j),fac(i+j+2))
def dot(p,q):
    return sum(c*d*mon(r+x,s+y) for (r,s),c in p.items() for (x,y),d in q.items())

def verify():
    G=128;k=5
    P=((0,G),(16,124),(65,99),(85,83),(G,0))
    assert boundary(P+((16,123),(49,104),(85,7)),G)==P
    tri,_=fan(k)
    assert len(tri)==k*(k+1)//2 and all(i+j+h==k and min(i,j)>=0 and h>=1 for i,j,h in tri)
    ref=[expand(*a) for a in tri]
    # Assemble each sector in the original two Cartesian derivatives.
    T=fac(2*k+2)
    blk=[]
    for (x,y),(a,b) in zip(P,P[1:]):
        w=y*a-x*b
        dx=[diff(p,-G*b,G*y) for p in ref]
        dy=[diff(p,G*a,-G*x) for p in ref]
        blk.append({(i,j):(T*dot(dx[i],dx[j]),T*dot(dy[i],dy[j]),T*w*w*dot(ref[i],ref[j]))
                    for i in range(len(ref)) for j in range(i,len(ref))})
    cnt=0
    for r in (0,1,2):
        m,n=pattern(P,k,r,tri)
        n1,items=packed(P,k,r,G)
        assert n1==n and len(m)==len(items)==len(blk)
        for c in range(1,len(m)):
            for i in range(k):
                assert m[c-1][tri.index((0,i,k-i))]==m[c][tri.index((i,0,k-i))]
        if r&1:assert all(m[0][tri.index((i,0,k-i))]<0 for i in range(k))
        if r&2:assert all(m[-1][tri.index((0,i,k-i))]<0 for i in range(k))
        for c,(w,L) in enumerate(items):
            x,y=P[c];a,b=P[c+1]
            assert w==y*a-x*b and len(set(j for j in m[c] if j>=0))==sum(j>=0 for j in m[c])
            indices={j:i for i,j in enumerate(m[c]) if j>=0}
            assert len(L)==len(indices)*(len(indices)+1)//2==len({(i,j) for i,j,*z in L})
            for i,j,u,v,d in L:
                assert 0<=i<=j<n and (u,v,d)==blk[c][tuple(sorted((indices[i],indices[j])))]
                cnt+=1
    print('PASS fan:',cnt,'local entry triples by monomial integration and all interface traces.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
