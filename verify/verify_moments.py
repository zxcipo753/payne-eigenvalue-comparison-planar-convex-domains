"""Exact polynomial checks of the transverse and longitudinal form identities."""
from fractions import Fraction as Rat
from functools import lru_cache
from pathlib import Path
import re


def add(*terms):
    result = [Rat(0)]*max(len(poly) for _, poly in terms)
    for weight, poly in terms:
        for power, coeff in enumerate(poly):
            result[power] += weight*coeff
    return tuple(result)


def derivative(poly):
    return tuple(power*poly[power] for power in range(1, len(poly)))


def at(poly, location):
    return sum(value*location**power for power, value in enumerate(poly))


@lru_cache(None)
def inner(first, second, symmetric=True):
    return sum(left*right*Rat(1, row+col+1)
               for row, left in enumerate(first) if left
               for col, right in enumerate(second) if right and (not symmetric or (row+col)%2 == 0))


@lru_cache(None)
def legendre(degree):
    if degree == 0:
        return (Rat(1),)
    if degree == 1:
        return Rat(0), Rat(1)
    return add((Rat(2*degree-1, degree), (0,)+legendre(degree-1)),
               (Rat(1-degree, degree), legendre(degree-2)))


def integrate(poly):
    result = (0,)+tuple(coeff/Rat(power+1) for power, coeff in enumerate(poly))
    return (-at(result, -1),)+result[1:]


def transverse():
    checked = 0
    for offset in (1, 2):
        terms = {}
        for index in range(offset, 25):
            highest = add((2*index+1, legendre(index)))
            lower = integrate(highest)
            value = lower if offset == 1 else integrate(lower)
            for endpoint in (-1, 1):
                assert at(value, endpoint) == 0
                if offset == 2:
                    assert at(derivative(value), endpoint) == 0
            moments = [inner(value, legendre(pos)) for pos in range(6)]
            base, linear, second, third = moments[:4]
            coeffs = ([-base, -3*linear, -base-5*second, -3*linear-7*third] if offset == 1
                      else [3*base, 15*linear, 10*base+35*second, 42*linear+63*third])
            assert coeffs == [int(index == offset+pos) for pos in range(4)]
            for row in range(6):
                total = Rat(0)
                for col in range(row%2, row+1, 2):
                    factor = -1 if offset == 1 else sum(2*pos+1 for pos in range(col+1, row+2, 2))
                    total += moments[col]*(2*col+1)*factor
                assert total == int(index == row+offset)
            terms[index] = highest, lower
            for other, (high, low) in terms.items():
                assert inner(high, highest) == (2*index+1 if index == other else 0)
                expected = 0
                if index == other:
                    expected = Rat(1, 2*index-1)+Rat(1, 2*index+3)
                if index == other+2:
                    expected = -Rat(1, 2*other+3)
                assert inner(low, lower) == expected
                checked += 1
        for index in range(offset+19, offset+22):
            assert (3-offset)*(2*index+1) > 192*(Rat(1, 2*index-1)+Rat(1, 2*index+3))
    return checked


def changes():
    checked = 0
    for shift in (Rat(-7, 3), Rat(-1, 9), Rat(0), Rat(7, 10), Rat(3)):
        for stretch in (Rat(1, 4), Rat(3, 5), Rat(1), Rat(17, 12), Rat(9, 2)):
            change = [[Rat(0)]*6 for _ in range(6)]
            change[0][0] = Rat(1)
            for row in range(5):
                for col in range(row+1):
                    value = change[row][col]*(2*row+1)/(row+1)
                    change[row+1][col] += value*shift
                    edge = value*stretch/(2*col+1)
                    change[row+1][col+1] += edge*(col+1)
                    if col:
                        change[row+1][col-1] += edge*col
                    if row > col:
                        change[row+1][col] -= change[row-1][col]*row/(row+1)
            for degree in range(6):
                for point in (Rat(-1), Rat(-1, 2), Rat(0), Rat(1, 5), Rat(2, 3), Rat(1)):
                    assert at(legendre(degree), shift+stretch*point) == sum(
                        weight*at(legendre(index), point) for index, weight in enumerate(change[degree]))
                checked += 1
    return checked


def longitudinal():
    header = Path(__file__).with_name('moment_bound.hpp').read_text()
    shape = [(1, 0, -3, 2), (0, 1, -2, 1), (0, 0, 3, -2), (0, 0, -1, 1)]
    for pos, poly in enumerate(shape):
        assert [at(current, side) for side in (0, 1) for current in (poly, derivative(poly))] == [int(test == pos) for test in range(4)]
    for name, denominator in [('mass', 420), ('gradient', 30), ('bending', 1)]:
        line = next(line for line in header.splitlines() if line.startswith('constexpr int '+name+'['))
        entries = list(map(int, re.findall(r'-?\d+', line.split('=')[1])))
        assert entries == [denominator*inner(first, second, False) for first in shape for second in shape]
        shape = list(map(derivative, shape))
    assert 28+Rat(90, 9) < 4*Rat(98696, 10000)
    for num in range(1, 20):
        base, linear, second, cross = Rat(17-num), Rat(23*num), Rat(100+num), Rat(19-num)
        factor = Rat(num, 300)
        det = (base*second-cross**2)/5
        denom = 1+factor*(base+second/5+factor*det)
        reduced = [[(base+factor*det)/denom, 0, cross/denom],
                   [0, linear/(1+factor*linear/3), 0],
                   [cross/denom, 0, (second+5*factor*det)/denom]]
        original = [[base, 0, cross], [0, linear, 0], [cross, 0, second]]
        for row in range(3):
            for col in range(3):
                product = sum(factor*original[row][pos]*reduced[pos][col]/(2*pos+1) for pos in range(3))
                assert reduced[row][col]+product == original[row][col]
        for first, last in [(1, 5), (3, 7)]:
            det = (base*second-cross**2)/(first*last)
            denom = 1+factor*(base/first+second/last+factor*det)
            reduced = [[(base+first*factor*det)/denom, cross/denom],
                       [cross/denom, (second+last*factor*det)/denom]]
            for row in range(2):
                for col in range(2):
                    product = sum(factor*original[2*row][2*pos]*reduced[pos][col]/weight
                                  for pos, weight in enumerate([first, last]))
                    assert reduced[row][col]+product == original[2*row][2*col]
        original = [[Rat((row+1)*(col+1)+num*(row == col)) if (row+col)%2 == 0 else Rat(0)
                     for col in range(6)] for row in range(6)]
        reduced = [row.copy() for row in original]
        for pos in range(6):
            divisor = 2*pos+1+factor*reduced[pos][pos]
            assert divisor > 0
            column = [row[pos] for row in reduced]
            for row in range(6):
                for col in range(6):
                    reduced[row][col] -= factor*column[row]*column[col]/divisor
        for row in range(6):
            for col in range(6):
                product = sum(factor*original[row][pos]*reduced[pos][col]/(2*pos+1) for pos in range(6))
                assert reduced[row][col]+product == original[row][col]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    longitudinal()
    print('PASS longitudinal forms, 19 reductions,', changes(), 'changes and', transverse(), 'transverse pairs')
