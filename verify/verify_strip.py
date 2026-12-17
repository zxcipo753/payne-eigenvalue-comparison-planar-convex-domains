"""Exact directional spectral excess and strip cutoffs."""
from fractions import Fraction as Rat
from verify_slab import machin, verify as check_slab
from verify_moments import derivative, inner, legendre


def verify():
    check_slab()
    square = machin()[1]**2
    bounds = (1, 5, 13, 25, 42, 62, 88, 119, 155, 195, 241, 293,
              350, 413, 481, 555, 634, 720, 812, 909, 1013)
    cutoffs = {2: '1.212', 4: '1.0656', 6: '1.0313', 8: '1.0177',
               10: '1.0114', 12: '1.0078', 16: '1.0043', 20: '1.0027'}
    for index, bound in enumerate(bounds[1:], 1):
        assert bounds[index-1] < bound
        worst = [min(5*prior, 3*bound) for prior in bounds[:index]]
        assert sum((5*bound-term)*(bound-term) for term in worst) >= 0
        if index in cutoffs:
            excess = Rat(cutoffs[index])-1
            assert square*(1+excess*bound) < Rat('37.08')
        for pos in range(index+1):
            first, second = derivative(legendre(index)), derivative(legendre(pos))
            value = inner(first, second)-inner((0, 0)+first, second)
            assert value == index*(index+1)*inner(legendre(index), legendre(pos))
    print('PASS 20 directional recursion bounds, 8 strip thresholds and 230 Legendre pairs')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
