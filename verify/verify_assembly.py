"""Cross-check full fan and slice inertia by independent rational assembly."""
from fractions import Fraction as Rat
from functools import lru_cache
from math import comb
from pathlib import Path
import subprocess
import tempfile
from uncond_fan import fan
from verify_central import build
from verify_ellipses import eigbound
from verify_fan import diff, dot, expand
from verify_moments import add, derivative, inner, integrate, legendre


def inertia(entries):
    order = 1+max(max(pair) for pair in entries)
    results = []
    for upper in (False, True):
        rows = [{} for _ in range(order)]
        for (row, col), value in entries.items():
            rows[row][col] = (value.numerator << 120)//value.denominator
        results.append(eigbound(rows, upper))
    assert results[0] == results[1]
    return results[0]


@lru_cache(None)
def polygon_forms(points, aspect):
    terms, _ = fan(5)
    polys = [expand(*term) for term in terms]
    labels = {}
    entries = {}
    for pos, (horizontal, vertical) in enumerate(points):
        before = (pos-1)%len(points)
        first, second = points[before]
        det = first*vertical-second*horizontal
        assert det > 0
        mapping = []
        for left, right, center in terms:
            if center == 5:
                key = ('center',)
            elif left*right == 0:
                key = ('edge', before if left else pos, center)
            else:
                key = ('face', pos, left, right)
            mapping.append(labels.setdefault(key, len(labels)))
        assert len(set(mapping)) == len(terms)
        first_part = [diff(poly, vertical, -second) for poly in polys]
        second_part = [diff(poly, -horizontal, first) for poly in polys]
        for row, test in enumerate(polys):
            for col in range(row+1):
                pair = tuple(sorted((mapping[row], mapping[col])))
                energy = dot(first_part[row], first_part[col])/aspect**2+dot(second_part[row], second_part[col])
                stiffness, mass = entries.get(pair, (0, 0))
                entries[pair] = stiffness+energy/det, mass+det*dot(test, polys[col])
    return entries


def polygon_count(points, aspect, level):
    forms = polygon_forms(tuple(points), aspect)
    return inertia({pair: stiffness-level*mass for pair, (stiffness, mass) in forms.items()})


def inverse(matrix):
    size = len(matrix)
    work = [line+[Rat(row == col) for col in range(size)] for row, line in enumerate(matrix)]
    for pivot in range(size):
        divisor = work[pivot][pivot]
        assert divisor
        work[pivot] = [entry/divisor for entry in work[pivot]]
        for row in range(size):
            if row != pivot:
                factor = work[row][pivot]
                work[row] = [entry-factor*test for entry, test in zip(work[row], work[pivot])]
    return [row[size:] for row in work]


def product(first, second):
    columns = list(zip(*second))
    return [[sum(left*right for left, right in zip(row, col)) for col in columns] for row in first]


def conjugate(matrix, change):
    return product(list(zip(*change)), product(matrix, change))


@lru_cache(None)
def integrals(size, offset):
    total = size+18
    highest = [add((2*index+1, legendre(index))) for index in range(offset, offset+total)]
    lower = list(map(integrate, highest))
    values = lower if offset == 1 else list(map(integrate, lower))
    powers = range(size)
    change = inverse([[inner(legendre(row), values[col]) for col in powers] for row in powers])
    entries = []
    for row, test in enumerate(highest):
        for col, trial in enumerate(highest):
            leading = (3-offset)*inner(test, trial)
            other = inner(lower[row], lower[col])
            if leading or other:
                entries.append((row, col, leading, other))
    return change, entries


def raw_form(size, offset, parameter):
    total = size+18
    change, entries = integrals(size, offset)
    matrix = [[0]*total for _ in range(total)]
    for row, col, leading, other in entries:
        matrix[row][col] = leading-parameter*other
    for pos in (total-1, total-2):
        matrix[pos][pos] -= parameter/(2*(offset+pos)+3)
    for pos in reversed(range(size, total)):
        assert matrix[pos][pos] > 0
        for row in range(pos):
            if matrix[row][pos]:
                for col in range(pos):
                    if matrix[pos][col]:
                        matrix[row][col] -= matrix[row][pos]*matrix[pos][col]/matrix[pos][pos]
    return conjugate([line[:size] for line in matrix[:size]], change)


def check_tables(exe):
    rows = iter(subprocess.check_output([str(exe), '--tables'], text=True).splitlines())
    checked = 0
    for size, limit in ((3, 48), (4, 64), (6, 96)):
        for offset in (1, 2):
            omitted = offset+size+18
            assert 2*limit*(Rat(1, 2*omitted-1)+Rat(1, 2*omitted+3)) < (3-offset)*(2*omitted+1)
            for slot in range(16*limit+1):
                raw = raw_form(size, offset, Rat(slot, 16))
                for row in range(size):
                    for col in range(row, size):
                        value = raw[row][col]
                        assert value == raw[col][row]
                        if (row+col)%2:
                            assert value == 0
                        else:
                            low, high = (Rat(float.fromhex(field)) for field in next(rows).split())
                            assert low <= value <= high, (size, offset, slot, row, col)
                            checked += 1
    assert not list(rows)
    print('PASS all transverse table enclosures:', checked, 'entries')


@lru_cache(None)
def transverse(size, offset, parameter, ratio):
    powers = range(size)
    raw = raw_form(size, offset, parameter)
    shifted = [row.copy() for row in raw]
    for pos in powers:
        shifted[pos][pos] += (2*pos+1)*(28 if offset == 1 else 90)/ratio**offset
    loss = conjugate(inverse(shifted), raw)
    return [[ratio**offset*(raw[row][col]-loss[row][col]) for col in powers] for row in powers]


def slice_count(cells, size, aspect, level, left=None):
    step = 2*aspect/len(cells)
    assert left is None or 0 < left <= aspect
    stretch = 0 if left is None else (aspect/left)**2-1
    constant = Rat('9.8696')
    largest = 0
    entries = {}
    shape = [(1, 0, -3, 2), (0, 1, -2, 1), (0, 0, 3, -2), (0, 0, -1, 1)]
    forms = []
    for _ in range(3):
        forms.append([[inner(test, trial, False) for trial in shape] for test in shape])
        shape = list(map(derivative, shape))
    powers = range(size)
    leading = [[Rat((2*row+1)*(row == col)) for col in powers] for row in powers]
    for pos, (bottom, top) in enumerate(cells):
        center, half = (top+bottom)/2, (top-bottom)/2
        parameter, ratio = level*half**2, step**2/half**2
        assert ratio <= Rat(2, 5)
        if left is None:
            assert (16*parameter).denominator == 1
        penalty = stretch*max(0, level-2*constant/aspect**2-constant/(2*half**2))
        largest = max(largest, penalty)
        change = [[sum(legendre(row)[power]*comb(power, col)*(-center)**(power-col)/half**power
                       for power in range(col, row+1)) for col in powers] for row in powers]
        blocks = [conjugate(transverse(size, 2, parameter, ratio), change),
                  conjugate(transverse(size, 1, parameter+penalty*half**2, ratio), change)]
        blocks.append(conjugate(leading, change))
        traces = [(slot, moment, (2*(pos-1)+slot)*size+moment) for slot in range(4)
                  for moment in powers if 0 < pos+slot//2 < len(cells)]
        for slot, moment, row in traces:
            for other, power, col in traces:
                if row > col:
                    continue
                value = sum(form[slot][other]*block[moment][power] for form, block in zip(forms, blocks))/half
                entries[row, col] = entries.get((row, col), 0)+value
    if stretch:
        assert largest > 0
    return inertia(entries)


def verify():
    requests = []
    expected = []
    def include(data, aspect, level, mode):
        coordinates = [(Rat(first, 4), Rat(second, 4)) for first, second in data]
        header = [mode, len(data), aspect*250, aspect*250, level*10000]
        requests.append(' '.join(map(str, header+[component*250000 for pair in data for component in pair])))
        value = (slice_count(coordinates, mode, Rat(aspect, 4), level) if mode else
                 polygon_count(coordinates, Rat(aspect, 4), level))
        expected.append(value)
    for points in ([(4, 2), (-3, 4), (-4, -5), (3, -3)],
                   [(5, 1), (2, 4), (-3, 4), (-5, 0), (-1, -6)]):
        for level in (6, 9, 12, 15, 19, 24):
            include(points, 7, level, 0)
    for cells in ([(-4, 4)]*16, [(-2, 2), (-3, 3), (-3, 5), (-3, 5), (-2, 6), (-3, 7),
                   (-4, 6), (-4, 6), (-5, 5), (-5, 5), (-6, 4), (-5, 3), (-5, 3), (-4, 2), (-4, 2), (-3, 1)]):
        for mode in (3, 4, 6):
            for level in (9, 12, 15, 18, 21, 24):
                include(cells, 8, level, mode)
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'assembly'
        build(Path(__file__).resolve().parent, exe, 'verify_assembly.cpp')
        check_tables(exe)
        actual = list(map(int, subprocess.check_output([str(exe)], input='\n'.join(requests)+'\n', text=True).split()))
    assert actual == expected, (actual, expected)
    print('PASS independent full-matrix counts:', len(expected), 'from', min(actual), 'to', max(actual))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
