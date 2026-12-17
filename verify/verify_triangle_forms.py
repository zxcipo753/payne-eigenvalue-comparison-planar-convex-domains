"""Check assembled triangle forms on a separate global polynomial basis."""
from math import factorial as fac
from fractions import Fraction as F
from verify_all_triangles import affine_forms,DEG

def homogeneous(a,b,m,k):
    # Barycentric coordinates ordered by the global vertices
    # (0,0),(2,0),(0,2). Restrict to sector m, multiply by 3^k.
    h={(0,0):1}
    for index in [1]*a+[2]*b+[0]+[-1]*(k-1-a-b):
        f={}
        for (i,j),c in h.items():
            terms=[(0,0,3),(1,0,3),(0,1,3)] if index<0 else [
                (0,0,2),(1,0,6*int(index==m)),(0,1,6*int(index==(m+1)%3))]
            for x,y,t in terms:
                if t:f[i+x,j+y]=f.get((i+x,j+y),0)+t*c
        h=f
    return h

def global_vec(a,b,k):
    u=[]
    H=[homogeneous(a,b,m,k) for m in range(3)]
    for m,p in enumerate(H):
        assert all(i+j<k for i,j in p)
        for i in range(k):assert p.get((0,i),0)==H[(m+1)%3].get((i,0),0)
        u.extend(p.get((i,j),0) for i in range(1,k) for j in range(1,k-i))
    for p in H:u.extend(p.get((i,0),0) for i in range(1,k))
    u.append(H[0][0,0])
    return u

def poly(a,b):return {(a,b):2,(a+1,b):-1,(a,b+1):-1}
def dx(p):return {(i-1,j):i*t for (i,j),t in p.items() if i}
def dy(p):return {(i,j-1):j*t for (i,j),t in p.items() if j}
def dot(p,q):
    return sum(F(a*b*fac(i+x)*fac(j+y)*2**(i+j+x+y+2),fac(i+j+x+y+2))
               for (i,j),a in p.items() for (x,y),b in q.items())

def verify():
    k=DEG
    n,D=affine_forms(k)
    V=[(global_vec(i,j,k),poly(i,j)) for i in range(1,k) for j in range(1,k-i)]
    s=fac(2*k+2)*108*(9**k)
    count=0
    for m,(v,p) in enumerate(V):
        assert len(v)==n
        for w,q in V[m:]:
            a=[0,0,0,0]
            for i,j,x,y,c,t in D:
                g=v[i]*w[j]+(v[j]*w[i] if i!=j else 0)
                a[0]+=x*g;a[1]+=y*g;a[2]+=c*g;a[3]+=t*g
            assert a==[s*dot(dx(p),dx(q)),s*dot(dy(p),dy(q)),
                       s*(dot(dx(p),dy(q))+dot(dy(p),dx(q))),s*dot(p,q)]
            count+=1
    print('PASS triangle forms:',count,'global polynomial pairs, including both cross derivatives.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
