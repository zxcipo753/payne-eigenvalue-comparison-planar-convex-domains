"""Fourth shifted comparison on convex planar domains by John aspect."""
from fractions import Fraction
from verify_central import count, cutoff, verify_cover


def check(start, stop, stops, mode=3):
    cover = []
    left = start
    for right, bins, cells in stops:
        assert left < right
        cover.append((left, right, cutoff(left, 4, 100), bins, cells))
        left = right
    assert left == stop
    if stop == 26000:
        assert count(Fraction(26), Fraction(309, 100), False, 40) > 4
        print('PASS fourth terminal half-line from 26', flush=True)
    verify_cover(cover, 4, mode, 100)


def elongated():
    check(2100, 26000, (
        (2130, 32, 64), (2165, 32, 64), (2210, 32, 64), (2260, 32, 64),
        (2325, 32, 64), (2410, 32, 64), (2500, 32, 64), (2580, 32, 72),
        (2660, 32, 72), (2730, 32, 72), (2800, 32, 72), (2860, 32, 72),
        (2920, 32, 72), (2970, 32, 72), (3020, 32, 72), (3065, 32, 72),
        (3105, 32, 72), (3140, 32, 72), (3170, 32, 72), (3200, 32, 72),
        (3235, 32, 72), (3275, 32, 72), (3320, 32, 72), (3375, 32, 72),
        (3440, 32, 72), (3520, 32, 72), (3620, 32, 72), (3750, 32, 72),
        (3910, 32, 72), (4120, 32, 80), (4400, 32, 80), (4750, 24, 80),
        (5200, 24, 80), (5800, 24, 88), (6600, 24, 96), (7650, 24, 112),
        (9000, 24, 128), (10700, 24, 144), (12800, 24, 176),
        (15400, 24, 200), (18400, 24, 208), (21900, 24, 224), (26000, 24, 248),
    ))


def round_end():
    check(1000, 1500, (
        (1030, 32, 56), (1065, 32, 56), (1105, 32, 56), (1150, 32, 56),
        (1200, 32, 56), (1250, 32, 56), (1300, 32, 56), (1345, 32, 56),
        (1385, 32, 56), (1420, 32, 56), (1450, 32, 56), (1475, 32, 56),
        (1500, 32, 56),
    ), 7)


def upper_middle():
    endpoints = (1830, 1840, 1850, 1860, 1870, 1880, 1892, 1905, 1920,
                 1936, 1954, 1974, 1995, 2018, 2043, 2070, 2100)
    check(1820, 2100, [(right, 40, 72) for right in endpoints], 8)


def lower_middle():
    endpoints = (1525, 1550, 1575, 1600, 1623, 1645, 1665, 1685, 1703, 1720,
                 1736, 1751, 1765, 1778, 1790, 1800, 1810)
    check(1500, 1810, [(right, 40, 72) for right in endpoints], 8)
    check(1810, 1820, [(1820, 32, 56)], 7)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    elongated()
    round_end()
    upper_middle()
    lower_middle()
