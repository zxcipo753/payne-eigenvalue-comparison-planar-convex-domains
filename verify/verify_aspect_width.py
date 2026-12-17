"""Check the positive continuous correction in main.tex, eq:penalty, against C++."""
from pathlib import Path
import subprocess
import tempfile

from verify_assembly import Rat, slice_count
from verify_central import build


def verify():
    intervals = ((1500, 1520, 125660), (1739, 1749, 120000), (1810, 1820, 168523),
                 (2500, 2520, 149864), (3300, 3900, 128500), (3100, 4100, 117531))
    profile = [(-1000000, 1000000), (-925913, 1120501), (-1315264, 902003), (-1173501, 793625)]
    requests, expected = [], []
    for left, right, level in intervals:
        assert 0 < left < right
        aspect, target = Rat(right, 1000), Rat(level, 10000)
        cells = profile*(4 if right < 3000 else 8)
        coordinates = [(Rat(low, 10**6), Rat(high, 10**6)) for low, high in cells]
        for moments in (3, 4, 6):
            exact = slice_count(coordinates, moments, aspect, target, Rat(left, 1000))
            if right == 4100 and moments == 3:
                uncorrected = slice_count(coordinates, moments, aspect, target, aspect)
                assert (uncorrected, exact) == (5, 7)
            for mode in ((3, -3) if moments == 3 else (moments,)):
                header = [mode, len(cells), left, right, level]
                requests.append(' '.join(map(str, header+[value for pair in cells for value in pair])))
                expected.append(exact)
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'assembly'
        build(Path(__file__).resolve().parent, exe, 'verify_assembly.cpp')
        output = subprocess.check_output([str(exe)], input='\n'.join(requests)+'\n', text=True)
    actual = list(map(int, output.split()))
    assert actual == expected and len(actual) == 24, (actual, expected)
    print('PASS positive aspect corrections: 24 ordinary and dyadic counts on six intervals.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
