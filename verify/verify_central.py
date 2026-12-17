"""Continuous aspect cover and driver for the central convex comparison."""
from fractions import Fraction
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from verify_ellipses import count
from verify_slab import verify as check_slab


BUILD_FLAGS = ('-std=c++17', '-O3', '-fno-fast-math', '-ffp-contract=off', '-Wall', '-Wextra')


def subdivision(index):
    if index == 4:
        return (
            (1025, 80, 56), (1060, 80, 56), (1120, 72, 56), (1200, 64, 56),
            (1300, 64, 56), (1400, 64, 56), (1500, 64, 56), (1590, 64, 56),
            (1660, 64, 56), (1730, 64, 56), (1790, 64, 56), (1840, 64, 56),
            (1890, 64, 56), (1950, 64, 56), (2040, 64, 56), (2150, 64, 56),
            (2300, 64, 56), (2500, 64, 56), (2650, 64, 64), (2800, 64, 64),
            (2910, 64, 64), (3010, 64, 64), (3100, 64, 64), (3180, 64, 64),
            (3260, 64, 64), (3350, 64, 64), (3470, 64, 64), (3620, 64, 64),
            (3800, 64, 64), (4100, 64, 64), (4500, 64, 72), (5000, 64, 80),
            (5700, 64, 88), (6500, 64, 96), (7600, 64, 112), (9200, 64, 128),
        )
    assert index == 2
    return (
        (1150, 48, 48), (1290, 48, 48), (1400, 56, 48), (1470, 64, 48),
        (1520, 64, 56), (1570, 72, 56), (1610, 72, 56), (1640, 80, 64),
        (1665, 80, 64), (1685, 80, 64), (1705, 80, 64), (1725, 80, 64),
        (1745, 80, 64), (1765, 80, 64), (1790, 80, 64), (1820, 80, 64),
        (1860, 80, 56), (1910, 80, 56), (1980, 72, 56), (2070, 72, 56),
        (2200, 72, 56), (2400, 72, 56), (2700, 64, 56), (3050, 64, 56),
        (3500, 64, 64), (4100, 64, 72), (5300, 64, 100),
    )


def cutoff(left, index, factor):
    axis = Fraction(left, 1000)
    degree = 14 if left < 2500 else (26 if left < 9000 else 32)
    low, high = 0, 400000 if index <= 4 else 1200000
    while low+1 < high:
        mid = (low+high)//2
        if count(axis, Fraction(mid, 100*factor), False, degree) > index:
            high = mid
        else:
            low = mid
    assert count(axis, Fraction(high, 100*factor), False, degree) > index
    return high


def blocks(index, mirror=False):
    end = 1000
    intervals = subdivision(index)
    if mirror and index == 2:
        intervals += ((6600, 48, 96), (8200, 48, 120), (10200, 48, 144),
                      (12500, 48, 176), (15000, 48, 200))
    elif mirror and index == 4:
        extra = (1250, 1350, 1450, 1550, 1625, 1695, 1760, 1815,
                 1865, 1920, 1990, 2095, 2225, 2400)
        intervals = tuple(sorted(intervals+tuple((right, 64, 56) for right in extra)))
        intervals += ((10800, 48, 160), (12600, 48, 176), (15000, 48, 208),
                      (17700, 48, 180), (21500, 48, 208), (26000, 48, 248))
    for right, bins, cells in intervals:
        left = end
        assert left < right
        yield left, right, cutoff(left, index, 101), bins, cells
        end = right
    assert count(Fraction(end, 1000), Fraction(927, 303 if mirror else 202), False, 38) > index


def build(root, exe, source):
    compiler = shutil.which('c++')
    assert compiler
    subprocess.run([compiler, *BUILD_FLAGS, str(root / source), '-o', str(exe)], check=True)


def verify_cover(cover, index, mode, factor):
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    root = Path(__file__).resolve().parent
    check_slab()
    print('PASS ellipse upper bounds:', len(cover), 'left endpoints', flush=True)
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'central'
        build(root, exe, 'verify_polygons.cpp' if mode in (4, 5) else 'verify_central.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE) as process:
            for block in cover:
                print(*block, index, factor, mode, file=process.stdin)
            process.stdin.close()
            totals = dict(roots=0, leaves=0, slabs=0, discarded=0, refined=0, fan=0)
            depth = 0
            for left, right, level, bins, cells in cover:
                result = process.stdout.readline().strip()
                print(result, flush=True)
                fields = result.split()
                assert fields[:5] == ['PASS', str(left), str(right), 'grid', str(bins)]
                data = dict(zip(fields[5::2], map(int, fields[6::2])))
                for name in totals:
                    totals[name] += data[name]
                depth = max(depth, data['depth'])
            assert process.stdout.read().split() == ['BLOCKS', str(len(cover))]
            assert process.wait() == 0
    print('PASS convex mode', mode, 'index', index, 'factor', str(factor)+'/100:', totals, 'maximum depth', depth, flush=True)


def verify(index, mode=0):
    verify_cover(list(blocks(index, mode != 0)), index, mode, 101)


def rotations():
    from verify_isodiametric import ROOTS, S, verify as check_roots
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    check_roots()
    cosine = Fraction(6545, 10000)
    assert 0 < 8*cosine-3 and (8*cosine-3)**2 < 5
    assert Fraction(123, 100)**2*cosine < 1
    for order in (1, 2):
        high = Fraction(ROOTS[order][0]+1, S)
        low = Fraction(ROOTS[order+1][0], S)
        assert 101*high**2 < 100*cosine*low**2
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'threefold'
        build(root, exe, 'verify_threefold.cpp')
        subprocess.run([str(exe)], check=True)
    print('PASS disk comparison and remaining rotations', flush=True)


if __name__ == '__main__':
    rotations()
    verify(4, 1)
    verify(4, 2)
    verify(2, 1)
    verify(2, 2)
    verify(4)
    verify(2)
