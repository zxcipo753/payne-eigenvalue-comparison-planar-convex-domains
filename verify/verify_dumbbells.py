"""Auxiliary dumbbell estimates, not used in the thin-cut proof of main.tex, Section 12.

These test the factorization, the height calculation, the sphere covariance
and the two variational square completions. Compact convergence, passing from
angular averages to branch choices and the PDE arguments are analytic.
"""
from fractions import Fraction as Q
from math import comb


def sphere_factorization():
    # Divide F(R) by 4 H^2 and replace H^(-2) by
    # (1-(1-a^2)y^2)/a^2. Compare polynomial coefficients in y.
    # After clearing 2A-a^2 they are polynomials in b,a^2 of degree at most
    # three separately. The grid also includes examples on both sides.
    n = 0
    signs = set()
    for beta in [Q(i, 25) for i in range(25)]:
        for a2 in [Q(i, 25) for i in range(1, 25)]:
            A = 1+beta
            den = 2*A-a2
            gamma = A*a2/den
            C, r = A-gamma, A+gamma
            disc = 1-beta*beta-a2
            assert C+r == 2*A and r*r-C*C == 4*A*gamma
            F = (1-A*gamma/a2,
                 2*beta-C,
                 beta**2-C*beta+A*gamma*(1-a2)/a2)
            assert tuple(den*x for x in F) == (disc, -2*disc, disc)
            signs.add((disc > 0)-(disc < 0))
            if disc == 0:
                assert C == 2*beta and r == 2
            n += 1
    assert signs == {-1, 0, 1}
    return n


def far_height():
    n = 0
    for B in [Q(i, 12) for i in range(13)]:
        A = 1+B
        for x in [Q(j, 31) for j in range(-30, 32)]:
            p2 = (1+x)/2
            ydiff = (1-p2)/(2*p2)
            limitF = 4*p2*ydiff**2/(2*A)
            H = lambda z: (1-z)**2/(8*A*A*(1+z))
            assert limitF/(2*A) == H(x)
            if x < 1:
                assert (H(x)+H(-x))/2 == (1+3*x*x)/(8*A*A*(1-x*x))
            n += 1
    return n


def mean_even(d, j):
    # E[(1-X^2)^j] for the first coordinate X under uniform sphere law.
    # Only j>=-1 and d>=4 are used.
    if j == -1:
        return Q(d-2, d-3)
    m = Q(1)
    for i in range(j):
        m *= Q(d-1+2*i, d+2*i)
    return m


def angular():
    n = 0
    for d in range(4, 64):
        # Up to a positive factor the even density is 4/(1-x^2)-3.
        total = 4*mean_even(d, -1)-3
        assert total == Q(d+1, d-3)
        for L in range(1, 24):
            normalized = (4*mean_even(d, L-1)-3*mean_even(d, L))
            normalized /= total * mean_even(d, L)
            assert 0 < normalized < 1
            assert 1-normalized == Q(8*L, (d+1)*(d+2*L-3))
            m = comb(d+L-1,L) - (comb(d+L-3,L-2) if L>=2 else 0)
            assert m >= 2
            n += 1
    return n


def energies():
    n = 0
    for d in range(2, 26):
        # Rellich coefficients for the same normalized t=1.
        h = Q(d,2)
        assert (2-h)-(1-h) == 1  # b(u,Xu)=1+boundary/2
        assert (1-h)+h == 1     # q(phi,Xphi)=1+boundary/2
        for i in range(1, 32):
            t = Q(7*d+1, 11)
            gap = Q(i, 33)
            J2 = gap**2 / 8
            theta = 1+gap
            s = t-theta*J2
            assert 0 < s < t
            # Outward: u,v Laplacian orthogonal. The squared off-diagonal
            # at s is reduced by (s/t)^2.
            assert (1+gap/2)*J2*(s/t)**2 < theta*J2
            # Inward: b_t(v)>=a^2 E^2/(1+gap), grad(v)^2<=C b_t(v)
            # yields the following bound on the increase.
            C = Q(i+1,5)
            B = Q(i+3,4)*J2/(1+gap)
            a2 = Q(i+3,4)
            assert B/(a2+C*B) == J2/(1+gap+C*J2)
            n += 1
    return n


def verify():
    print('dumbbell exact checks:', sphere_factorization(), 'sphere grid,',
          far_height(), 'heights,', angular(), 'angular moments,',
          energies(), 'form coefficients')


if __name__ == '__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    verify()
