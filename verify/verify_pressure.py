"""Pressure, transport and stress algebra for main.tex, Appendix B.3 and B.5, including (B.7).

Independent tensor-polynomial trials on [-1,1]^d. These do not verify
limit arguments, any geometric hypothesis, or general eigenvalue inequalities.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from itertools import product


# A term is a sorted tuple of pairs (field index, derivative coordinates).
# Coefficients are integers. All five fields are separable polynomials.
def add(*args):
    out = {}
    for arg in args:
        for t, c in arg.items():
            out[t] = out.get(t,0)+c
    return {t:c for t,c in out.items() if c}


def neg(a):
    return {t:-c for t,c in a.items()}


def mul(*args):
    out = {():1}
    for arg in args:
        tmp = {}
        for t,c in out.items():
            for w,z in arg.items():
                pair = tuple(sorted(t+w))
                tmp[pair] = tmp.get(pair,0)+c*z
        out = tmp
    return out


def D(a,i):
    out = {}
    for t,c in a.items():
        for j,(field,ids) in enumerate(t):
            new = (field,tuple(sorted(ids+(i,))))
            key = tuple(sorted(t[:j]+(new,)+t[j+1:]))
            out[key] = out.get(key,0)+c
    return out


def verify(d,seed):
    def poly(field,j):
        a,b,c = seed-2*j+field, 2*seed+field*j-3, seed*field-j+2
        if field<2:  # clamped
            return (1,a,b-2,-2*a,1-2*b,a,b)
        return (1,b,a,c)
    @lru_cache(None)
    def one(j,orders):
        p = [1]
        for field,order in orders:
            f = poly(field,j)
            g = [f[i]*factorial(i)//factorial(i-order) for i in range(order,len(f))]
            tmp = [0]*(len(p)+len(g)-1)
            for i,x in enumerate(p):
                for l,y in enumerate(g):
                    tmp[i+l] += x*y
            p = tmp
        return sum(Q(2*x,i+1) for i,x in enumerate(p) if i%2==0)
    @lru_cache(None)
    def moment(t):
        z = Q(1)
        for j in range(d):
            z *= one(j,tuple((f,ids.count(j)) for f,ids in t))
        return z
    def integral(a):
        return sum(c*moment(t) for t,c in a.items())
    I = range(d)
    u,v,p,r,eta = [{((f,()),):1} for f in range(5)]
    def residual(f):
        return neg(add(f,*(D(D(f,j),j) for j in I)))
    h,l = residual(u),residual(v)
    du,dv = add(h,neg(p)), add(l,neg(r))
    chi = mul(eta,r)
    uv = add(mul(u,v),neg(add(*(mul(D(u,j),D(v,j)) for j in I))))
    for i in I:
        lhs = add(mul(D(h,i),chi,v),mul(D(l,i),chi,u))
        rhs = neg(mul(D(chi,i),add(mul(du,v),mul(dv,u))))
        for j in I:
            S = add(mul(D(u,i),D(v,j)),mul(D(v,i),D(u,j)))
            if i==j:
                S = add(S,uv,mul(p,v),mul(r,u))
            rhs = add(rhs,neg(mul(r,S,D(eta,j))),neg(mul(D(l,j),eta,S)),
                      neg(mul(dv,D(mul(eta,S),j))))
        assert integral(lhs)==integral(rhs), (d,seed,i,'stress')
        # The transport sign uses the following equality before passage to a limit.
        f = D(u,i)
        pair = mul(eta,f)
        a = mul(D(h,i),pair)
        b = add(neg(mul(f,pair)),*(mul(D(f,j),D(pair,j)) for j in I))
        assert integral(a)==integral(b), (d,seed,i,'transport')
    w = mul(chi,v)
    a = add(neg(mul(w,w)),*(mul(D(w,j),D(w,j)) for j in I))
    b = add(mul(chi,chi,l,v),*(mul(v,v,D(chi,j),D(chi,j)) for j in I))
    assert integral(a)==integral(b), (d,seed,'product')
    return d


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    counts = [verify(d,seed) for d,seed in product((2,3,4,5,7,9),range(1,6))]
    print('PASS pressure and transport:',sum(counts),'of each identity and',
          len(counts),'products.')
