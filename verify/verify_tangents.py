"""All intersections of tangents to the maximal ellipse, with no side count bound."""
from pathlib import Path
import subprocess
import tempfile
from verify_central import build, cutoff


def verify():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    stops = (1550, 1585, 1615, 1640, 1660, 1678, 1693, 1708, 1720, 1732,
             1745, 1760, 1777, 1795, 1815, 1840, 1870, 1910, 1960, 2020, 2100)
    left = 1500
    blocks = []
    for right in stops:
        assert left < right
        blocks.append((left, right, cutoff(left, 2, 100), 72))
        left = right
    assert left == 2100
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'tangents'
        build(Path(__file__).resolve().parent, exe, 'verify_tangents.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
            for params in blocks:
                print(*params, file=process.stdin)
            process.stdin.close()
            leaves = discards = depth = 0
            for left, right, level, cells in blocks:
                line = process.stdout.readline().strip()
                print(line, flush=True)
                fields = line.split()
                assert fields[:5] == ['PASS', str(left), str(right), 'roots', '75']
                assert fields[5::2] == ['leaves', 'discards', 'depth']
                leaves += int(fields[6])
                discards += int(fields[8])
                depth = max(depth, int(fields[10]))
            assert process.stdout.read().split() == ['BLOCKS', str(len(blocks))]
            assert process.wait() == 0
    print('PASS tangents:', len(blocks), 'blocks,', leaves, 'leaves,', discards, 'discards, depth', depth)


if __name__ == '__main__':
    verify()
