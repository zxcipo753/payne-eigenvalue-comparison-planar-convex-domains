"""Continuous John-aspect gap for the second convex comparison."""
import os
from pathlib import Path
import subprocess
import tempfile
from verify_central import build, cutoff


def ranges(points):
    assert all(left < right for left, right in zip(points, points[1:]))
    return list(zip(points, points[1:]))


def edges():
    lower = [1500, 1520, 1538, 1554, 1568, 1580, 1590]
    upper = [1965, 1980, 2000, 2020, 2045, 2070, 2100]
    assert (lower[0], lower[-1], upper[0], upper[-1]) == (1500, 1590, 1965, 2100)
    verify([(left, right, cutoff(left, 2, 100), 40, 48) for left, right in ranges(lower)+ranges(upper)])


def blocks():
    endpoints = [1590, 1605, 1620, 1634, 1648, 1661, 1674, 1686, 1698, 1709, 1719,
                 1729, 1739, 1749, 1760, 1771, 1783, 1795, 1808, 1822, 1837,
                 1853, 1871, 1891, 1913, 1938, 1965]
    assert endpoints[0] == 1590 and endpoints[-1] == 1965
    return [(left, right, cutoff(left, 2, 100), 40, 48) for left, right in ranges(endpoints)]


def middle():
    verify(blocks())


def verify(cover):
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    print('PASS ellipse upper bounds:', len(cover), 'left endpoints', flush=True)
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'second'
        build(root, exe, 'verify_second.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
            for block in cover:
                print(*block, file=process.stdin)
            process.stdin.close()
            totals = dict(roots=0, nodes=0, leaves=0, discarded=0, probes=0, fallback=0)
            depth = 0
            for left, right, level, bins, cells in cover:
                line = process.stdout.readline().strip()
                print(line, flush=True)
                parts = line.split()
                assert parts[:5] == ['PASS', str(left), str(right), 'cutoff', str(level)]
                data = dict(zip(parts[5::2], map(int, parts[6::2])))
                assert data['roots'] == 2883 and data['nodes'] == 2*(data['leaves']+data['discarded'])-data['roots']
                for name in totals:
                    totals[name] += data[name]
                depth = max(depth, data['depth'])
            assert process.stdout.read().split() == ['BLOCKS', str(len(cover))]
            assert process.wait() == 0
    print('PASS second cover:', totals, 'maximum depth', depth, flush=True)


if __name__ == '__main__':
    edges()
    middle()
