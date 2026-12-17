"""Finite algebra for the exterior multipole and the logarithmic cutoff."""
from fractions import Fraction as F
from math import factorial,comb


def coeff_along_axis(d,j):
    # Coefficient of t^j in H_11((1+t)e_1) from the formula
    # H_11 = (|x|^2 - d x1^2) |x|^(-d-2).
    return (1-d)*sum(comb(2,k)*(-1)**(j-k)*comb(d+1+j-k,j-k)
                     for k in range(min(2,j)+1))


def verify():
    assert 24**20>5**20*16**11
    n=0
    for d in range(2,42):
        N=5*d
        assert F(2*N,2*N+d)==F(10,11)
        assert F(2*N,2*N+d) == 1-F(d,2*N+d)
        for j in range(N+1):
            assert coeff_along_axis(d,j)==(1-d)*(-1)**j*comb(d+j-1,j)
            n+=1
        # Repeated radial differentiation of a pole at s*a after (4).
        a=1
        for j in range(1,N):
            a*=-j
        assert a*(-1)**(N-1)==factorial(N-1)
    L=S=0
    for J in range(1,201):
        L+=F(1,J)
        S+=F(J+1,J**2)
        assert S/L**2<=2/L
    # Test the axial cone antiderivative as a trigonometric polynomial.
    for d in range(2,90):
        for j in range(1,20):
            x=F(j,20)
            s=2*x/(1+x*x)
            c=(1-x*x)/(1+x*x)
            assert s**d-(d-1)*c*c*s**(d-2)==(1-d*c*c)*s**(d-2)
    print('PASS corner estimates:',n,'Hessian coefficients, 200 cutoff sums, 1672 cone tests.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
