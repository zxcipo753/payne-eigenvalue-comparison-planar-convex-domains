"""Auxiliary product and minor tests; compare main.tex (11.1) and Appendix B.5.

Use tensor polynomials on [-1,1]^d with both clamped traces zero.
Classical functional-analytic results and limiting arguments are not automated.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial


def integrate_terms(*terms):
    """Integral of a product of polynomial derivatives."""
    p = [1]
    for coeff, j in terms:
        q = [coeff[i]*(factorial(i)//factorial(i-j)) for i in range(j,len(coeff))]
        out = [0]*(len(p)+len(q)-1)
        for a,x in enumerate(p):
            for b,y in enumerate(q):
                out[a+b] += x*y
        p = out
    return sum(Q(2*z,i+1) for i,z in enumerate(p) if i%2==0)


def factor(a,b):
    # (1-x^2)^2 (1+ax+bx^2)
    return (1,a,b-2,-2*a,1-2*b,a,b)


def verify_product(d,seed):
    u = [factor(seed+i,i-2) for i in range(d)]
    v = [factor(i-3,seed-2*i) for i in range(d)]
    chi = [(1,-seed-i,2*i,1,3-i) for i in range(d)]
    for f in u+v:
        for sign in (-1,1):
            assert sum(c*sign**j for j,c in enumerate(f)) == 0
            assert sum(j*c*sign**(j-1) for j,c in enumerate(f) if j) == 0

    @lru_cache(None)
    def one(l,a,b,c):
        return integrate_terms((u[l],a),(v[l],b),(chi[l],c))

    def I(a=(),b=(),c=()):
        s = Q(1)
        for l in range(d):
            s *= one(l,a.count(l),b.count(l),c.count(l))
        return s

    for i in range(d):
        # d_i(-Delta-1)u, integrated against chi*v, and its transpose
        lhs = -I((i,))-I((),(i,))
        rhs = I((),(),(i,))
        stress = I((),(),(i,))
        for j in range(d):
            lhs -= I((i,j,j))+I((),(i,j,j))
            rhs += I((),(),(i,j,j))-I((j,),(j,),(i,))
            rhs -= I((i,),(j,),(j,))+I((j,),(i,),(j,))
            stress += I((j,j),(),(i,))+I((),(j,j),(i,))+I((j,),(j,),(i,))
            stress -= I((i,),(j,),(j,))+I((j,),(i,),(j,))
        assert lhs == rhs == stress, (d,i,seed,lhs,rhs,stress)
    return d


def minor_checks():
    n = 0
    for d in range(2,14):
        for seed in range(15):
            U = [(j+1)*(j-seed)-1 for j in range(d+1)]
            H = [[(i+2)*(j+1)-seed*(i-j) for j in range(d+1)]
                 for i in range(d)]
            m = sum(x*x for x in U)
            for V in H:
                diff = m*sum(x*x for x in V)-sum(x*y for x,y in zip(U,V))**2
                assert diff == sum((U[i]*V[j]-U[j]*V[i])**2
                                   for i in range(d+1) for j in range(i))
                n += 1
    return n


def verify():
    # Three-ball exponent > 1/2, and the central cylinder is in the core.
    assert 5**2 < 24*Q(3,2) and 17 < Q(17,4)**2
    # Auxiliary fixed-count estimate at unit frequency and mass; cf. main.tex, Lemma 12.1.
    # d*delta_B <= 1/5 + 1/200, G>=19/20, 1+G<=41/20.
    assert Q(4)*Q(19,20)**2/Q(41,20) - Q(1,5)-Q(1,200) > 1
    n = sum(verify_product(d,s) for d,s in product(range(2,7),range(1,9)))
    print('PASS cutoff and stress identities:',n,'pairings,',minor_checks(),'minor tests')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
