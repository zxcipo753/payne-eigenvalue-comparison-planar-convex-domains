"""Angular gaps up to one fifth of a turn for the two low even indices."""
from fractions import Fraction
from pathlib import Path
import subprocess
import tempfile
from verify_central import build, cutoff, count, check_slab
from verify_support import endpoints


def ranges(index):
    stops = endpoints(index)
    if index == 2:
        stops += (3270, 3600, 4000)
    else:
        assert index == 4
        stops += (6550, 7000)
    left = 1000
    for right in stops:
        assert left < right
        level = cutoff(left, index, 100)
        if count(Fraction(right, 1000), Fraction(level*191, 1250000), True, 32) >= index:
            yield left, right, level, index, max(64, (right+59)//60)
        left = right
    assert count(Fraction(left, 1000), Fraction(927*125, 100*191), False, 40) > index
    print('PASS index', index, 'terminal slab from', left, 'thousandths', flush=True)


def verify():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    check_slab()
    blocks = [params for index in (2, 4) for params in ranges(index)]
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'wide'
        build(Path(__file__).resolve().parent, exe, 'verify_wide_gap.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
            for params in blocks:
                print(*params, file=process.stdin)
            process.stdin.close()
            totals = {2: [0, 0, 0], 4: [0, 0, 0]}
            for left, right, level, index, cells in blocks:
                line = process.stdout.readline().strip()
                print(line, flush=True)
                fields = line.split()
                assert fields[:7] == ['PASS', str(left), str(right), 'k', str(index), 'roots', '2642']
                assert fields[7::2] == ['leaves', 'rejected', 'depth']
                totals[index][0] += 1
                totals[index][1] += int(fields[8])
                totals[index][2] = max(totals[index][2], int(fields[12]))
            assert process.stdout.read().split() == ['BLOCKS', str(len(blocks))]
            assert process.wait() == 0
    print('PASS one-fifth gap: blocks, leaves, depth', totals)


if __name__ == '__main__':
    verify()
