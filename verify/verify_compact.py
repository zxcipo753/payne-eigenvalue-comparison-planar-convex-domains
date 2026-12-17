"""Independent rational audit of the accelerated three-moment and fan tests."""
import os
from pathlib import Path
import subprocess
import tempfile
from verify_assembly import Rat, polygon_count, raw_form, slice_count
from verify_central import build


def reduce_sector(matrix, parameter):
    base, linear, second = [matrix[pos][pos] for pos in range(3)]
    cross = matrix[0][2]
    for index in (0, 1, 2):
        diagonal = (base, linear, second)[index]
        pivot = (2*index+1)+parameter*diagonal
        assert pivot > 0
        weight = parameter/pivot
        if index == 0:
            base, cross, second = base-weight*base**2, cross-weight*base*cross, second-weight*cross**2
        elif index == 1:
            linear -= weight*linear**2
        else:
            base, cross, second = base-weight*cross**2, cross-weight*second*cross, second-weight*second**2
    return base, linear, second, cross


def tables(exe):
    unit = 1 << 24
    source = [[raw_form(3, offset, Rat(slot, 16)) for offset in (1, 2)] for slot in range(641)]
    rows = iter(subprocess.check_output([str(exe), '--table'], text=True).splitlines())
    checked = 0
    for index in range(68):
        limit = Rat(4+index%4, 1 << (21-index//4))
        for slot, forms in enumerate(source):
            values = [Rat(int(value), unit) for value in next(rows).split()]
            assert len(values) == 9 and values[0] == limit
            for offset, parameter in enumerate((limit/28, limit**2/90)):
                exact = reduce_sector(forms[offset], parameter)
                proposal = values[1+4*offset:5+4*offset]
                assert all(abs(entry) < 32768 for entry in proposal)
                base, linear, second, cross = [test-output for test, output in zip(exact, proposal)]
                assert min(base, linear, second) >= 0 and base*second >= cross*cross, (index, slot, offset)
                checked += 1
    assert not list(rows) and checked == 87176
    print('PASS dyadic lower sectors:', checked, 'rational matrix comparisons', flush=True)


def samples(exe):
    polygons = [(0, [(4, 2), (-3, 4), (-4, -5), (3, -3)]),
                (0, [(5, 1), (2, 4), (-3, 4), (-5, 0), (-1, -6)]),
                (1, []), (1, [(3, 4), (-4, 3), (-5, -1), (3, -3)])]
    profiles = [[(-4, 4)]*16, [(-3, 3), (-3, 5), (-2, 6), (-4, 6), (-5, 5), (-4, 4), (-5, 3), (-4, 2)]*2,
                [(-3, 3)]*4+[(-4, 4)]*12+[(-5, 5)]*8+[(-4, 2)]*4]
    cases = [(mode, data, level) for mode, data in polygons for level in (6, 9, 12, 15, 19, 24)]
    cases += [(2, data, level) for data in profiles for level in (6, 9, 10, 11, 12, 14, 17, 19)]
    requests = [' '.join(map(str, [mode, len(data), level]+[val*250000 for pair in data for val in pair]))
                for mode, data, level in cases]
    rows = subprocess.check_output([str(exe)], input='\n'.join(requests)+'\n', text=True).splitlines()
    assert len(rows) == len(cases)
    for line, (mode, data, level) in zip(rows, cases):
        result, *details = map(int, line.split())
        if mode == 2:
            cells = [(Rat(bottom, 4), Rat(top, 4)) for bottom, top in data]
            expected = slice_count(cells, 3, Rat(7, 4), level)
        else:
            assert len(details) == 1+2*details[0]
            points = [(Rat(horizontal, 10**6), Rat(vertical, 10**6))
                      for horizontal, vertical in zip(details[1::2], details[2::2])]
            expected = polygon_count(points, Rat(7, 4), level)
        assert result == expected, (mode, data, level, result, expected)
    print('PASS compact fan and slice cross-checks:', len(cases), 'independent matrix counts', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    with tempfile.TemporaryDirectory() as directory:
        program = Path(directory) / 'compact'
        build(Path(__file__).resolve().parent, program, 'verify_compact.cpp')
        samples(program)
        tables(program)
