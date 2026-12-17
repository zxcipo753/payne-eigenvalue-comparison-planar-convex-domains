"""Full convex contact cover for the elongated sixth comparison."""
from fractions import Fraction
import os
from pathlib import Path
import subprocess
import tempfile
from verify_central import build, check_slab, count, cutoff


def blocks():
    endpoints = (40000, 33000, 26500, 21300, 17300, 14300, 12000, 10200, 8900,
                 7900, 7100, 6400, 5900, 5500, 5200, 5000, 4850, 4700, 4550,
                 4430, 4310, 4190, 4070, 3950, 3850, 3760, 3680, 3610, 3550,
                 3500, 3450, 3400, 3350, 3300, 3240, 3180, 3120, 3060, 3000,
                 2940, 2880, 2820, 2760, 2700, 2640, 2580, 2560, 2540, 2520, 2500)
    assert endpoints[0] == 40000 and endpoints[-1] == 2500
    for right, left in zip(endpoints, endpoints[1:]):
        assert left < right
        cells = max(72, (right+99)//100) if left >= 3300 else 64
        yield left, right, cutoff(left, 6, 100), 24, cells


def verify(cover):
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'sixth'
        build(root, exe, 'verify_sixth.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
            for block in cover:
                print(*block, file=process.stdin)
            process.stdin.close()
            totals = dict(roots=0, nodes=0, leaves=0, discarded=0, probes=0, slabs=0)
            depth = 0
            for left, right, level, bins, cells in cover:
                line = process.stdout.readline().strip()
                print(line, flush=True)
                parts = line.split()
                assert parts[:5] == ['PASS', str(left), str(right), 'cutoff', str(level)]
                data = dict(zip(parts[5::2], map(int, parts[6::2])))
                assert data['roots'] == {24: 152, 32: 745, 40: 2883}[bins]
                assert data['nodes'] == 2*(data['leaves']+data['discarded'])-data['roots']
                for name in totals:
                    totals[name] += data[name]
                depth = max(depth, data['depth'])
            assert process.stdout.read().split() == ['BLOCKS', str(len(cover))]
            assert process.wait() == 0
    print('PASS sixth cover:', totals, 'maximum depth', depth, flush=True)


if __name__ == '__main__':
    check_slab()
    assert count(Fraction(40), Fraction(309, 100), False, 40) > 6
    print('PASS sixth terminal half-line from 40', flush=True)
    verify(list(blocks()))
