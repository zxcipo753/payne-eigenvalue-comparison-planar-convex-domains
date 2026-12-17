"""Rational checks for the directional moment and convex hull stability bounds."""
from fractions import Fraction as Rat
from math import comb, factorial
from verify_isodiametric import ROOTS, S, verify as check_roots


ELLIPTIC = ((95, 10790), (90, 11082), (85, 11437), (80, 11874),
            (75, 12409), (70, 13068), (65, 13873), (60, 14843),
            (58, 15280), (55, 15982), (54, 16228), (53, 16282))


def normalized_lower(order, square):
    term = total = Rat(1)
    for step in range(1, 32):
        term *= -square/(4*step*(order+step))
        total += term
    assert term < 0 and square < 4*32*(order+32)
    return total


def stability():
    upper_pi = Rat(22, 7)
    first = Rat(ROOTS[2][0]+1, S)**2
    second = Rat(ROOTS[3][0], S)**2
    assert first < 27 and second > 40 and first+Rat(5, 4) < second
    slope = second/(second-first)
    assert slope < 3
    assert (48*4/(3*upper_pi))**2 > (Rat(5, 4)*slope)**2 * 2**5
    assert Rat(5, 4)**2/4**5 > Rat(1, 10000)**2
    assert first+Rat(1, 10000) < 27
    assert 48-3*3 == 39 and 48*80*(1-Rat(27, 40)) == 1248
    assert 2-upper_pi/2 > Rat(1, 8)
    assert Rat(1248, 8**3*4096)/upper_pi > Rat(3, 20000)
    print('PASS width and hull stability constants')


def beta_integral(power, exponent):
    other = exponent-1-power
    return Rat(factorial(2*power)*factorial(2*other),
               2*4**(exponent-1)*factorial(power)*factorial(other)*factorial(exponent-1))


def ellipse():
    for exponent, entries in ((3, (3, 1)), (4, (5, 2, 1))):
        assert [comb(exponent-2, pos)*beta_integral(pos, exponent)
                for pos in range(exponent-1)] == [Rat(value, 2**(exponent+1)) for value in entries]
    second = Rat(ROOTS[3][0], S)**2
    for width, bound in ELLIPTIC:
        square = Rat(bound, 400)
        assert 0 < square < second
        inverse = Rat(100, width)**2
        extra = 24*(inverse**2-1)/(inverse+3)
        assert extra > 0
        assert 48*normalized_lower(2, square)+extra*normalized_lower(4, square) > 0
    print('PASS beta integrals and', len(ELLIPTIC), 'elliptic width cutoffs')


def disk_gap():
    step = Rat(11, 20)
    for order in range(3):
        lower = Rat(ROOTS[order][1], S)
        assert lower > Rat(11, 2) and lower-step/lower > order+3
        assert 2*(order+1)/lower < 1
        assert 4*(order+1)*(order+2)/lower**2 < Rat(7, 10)
        growth = 1/(1-2*step/lower)
        assert growth <= Rat(5, 4)
        assert 2*step*growth < 2*(order+1) and 2*step*growth/lower < Rat(3, 10)
        assert 2*step-(step/lower)**2 > 1
    assert Rat(ROOTS[3][0], S) > Rat(ROOTS[0][1]+1, S)
    assert Rat(ROOTS[2][0], S)**2-Rat(ROOTS[1][0]+1, S)**2 > 1
    print('PASS disk angular separation constants')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    check_roots()
    stability()
    ellipse()
    disk_gap()
