"""Arbitrary planar open sets with an inscribed ellipse and a support-gap bound."""
from fractions import Fraction
import os
from pathlib import Path
import subprocess
import tempfile
from verify_central import build, cutoff, check_slab
from verify_ellipses import count


def endpoints(index):
    if index == 2:
        return (1120, 1210, 1280, 1340, 1400, 1460, 1520, 1570, 1610, 1640,
                1665, 1685, 1700, 1715, 1730, 1745, 1760, 1780, 1805, 1840,
                1880, 1930, 1990, 2060, 2150, 2250, 2380, 2540, 2750, 3000)
    if index == 6:
        return (1015, 1030, 1050, 1075, 1100, 1130, 1170, 1210, 1260, 1310,
                1360, 1410, 1460, 1500, 1530, 1550, 1570, 1590, 1610, 1630,
                1650, 1670, 1690, 1710, 1730, 1750, 1775, 1800, 1830, 1860,
                1890, 1920, 1960, 2000, 2050, 2110, 2180, 2260, 2350, 2450,
                2560, 2680, 2810, 2960, 3120, 3300, 3500, 3720, 3960, 4230,
                4530, 4850, 5200, 5600, 6050, 6550, 7100, 7700, 8400)
    if index == 8:
        return (1010, 1020, 1035, 1050, 1070, 1090, 1110, 1130, 1150, 1170,
                1190, 1210, 1230, 1250, 1265, 1280, 1295, 1310, 1320, 1330,
                1340, 1350, 1360, 1370, 1380, 1390, 1400, 1410, 1420, 1430,
                1440, 1455, 1475, 1500, 1530, 1565, 1600, 1640, 1680, 1720,
                1760, 1800, 1840, 1880, 1920, 1960, 2000, 2040, 2080, 2120,
                2160, 2200, 2250, 2300, 2360, 2430, 2510, 2600, 2700, 2810,
                2930, 3050, 3180, 3320, 3470, 3630, 3800, 3980, 4170, 4370,
                4580, 4800, 5050, 5320, 5600, 5900, 6220, 6550, 6900, 7300,
                7740, 8240, 8800, 9400, 10100, 10900)
    if index == 10:
        return (1015, 1030, 1050, 1075, 1100, 1130, 1160, 1190, 1220, 1250,
                1280, 1310, 1340, 1370, 1400, 1430, 1460, 1490, 1520, 1550,
                1580, 1610, 1640, 1670, 1700, 1730, 1760, 1790, 1820, 1850,
                1880, 1910, 1940, 1970, 2000, 2040, 2090, 2150, 2210, 2270,
                2330, 2390, 2450, 2510, 2570, 2630, 2690, 2750, 2810, 2870,
                2940, 3020, 3110, 3210, 3320, 3430, 3540, 3660, 3780, 3910,
                4050, 4200, 4360, 4530, 4710, 4900, 5100, 5320, 5560, 5820,
                6100, 6400, 6720, 7060, 7420, 7800, 8200, 8630, 9100, 9600,
                10150, 10750, 11400, 12100, 12900, 13700)
    assert index == 4
    return (1050, 1100, 1150, 1200, 1250, 1300, 1350, 1400, 1450, 1490, 1530,
            1570, 1610, 1650, 1690, 1730, 1770, 1810, 1860, 1920, 2000, 2090,
            2190, 2300, 2420, 2550, 2690, 2810, 2930, 3050, 3170, 3290, 3420,
            3570, 3750, 3960, 4220, 4540, 4930, 5450, 6100)


def blocks(index):
    left = 1000
    for right in endpoints(index):
        assert left < right
        level = cutoff(left, index, 100)
        if count(Fraction(right, 1000), Fraction(level, 7500), True, 32 if right<=8000 else 48) >= index:
            assert right <= 5000
            yield left, right, level, index
        left = right
    assert count(Fraction(left, 1000), Fraction(927*3, 400), False, 40) > index


def verify():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    os.environ['OMP_NUM_THREADS'] = '1'
    check_slab()
    cover = [block for index in (2, 4, 6, 8, 10) for block in blocks(index)]
    print('PASS ellipse tests, terminal half-lines;', len(cover), 'blocks need support data', flush=True)
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'support'
        build(root, exe, 'verify_support.cpp')
        with subprocess.Popen([str(exe)], text=True, stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE) as process:
            for block in cover:
                print(*block, file=process.stdin)
            process.stdin.close()
            total = 0
            for left, right, level, index in cover:
                line = process.stdout.readline().strip()
                print(line, flush=True)
                fields = line.split()
                assert fields[:4] == ['Support', str(index), str(left), str(right)]
                assert fields[-4:-1] == ['open', '0', 'checks']
                total += int(fields[-1])
            assert process.stdout.read().split() == ['PASS', str(len(cover)), 'blocks']
            assert process.wait() == 0
    print('PASS support-gap test:', total, 'polygon tests', flush=True)


if __name__ == '__main__':
    verify()
