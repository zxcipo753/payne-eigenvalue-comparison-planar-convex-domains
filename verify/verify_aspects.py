"""Planar convex domains with no prescribed symmetry: inscribed ellipse aspects."""
from fractions import Fraction
from verify_central import count, cutoff, verify_cover


def cover_range(start, stop, blocks, factor):
    cover = []
    left = start
    for right, bins, cells in blocks:
        assert left < right
        cover.append((left, right, cutoff(left, 2, factor), bins, cells))
        left = right
    assert left == stop
    verify_cover(cover, 2, 3, factor)


def round_end():
    cover_range(1000, 1500, (
        (1080, 32, 56), (1160, 32, 56), (1230, 32, 56), (1290, 32, 56),
        (1340, 32, 56), (1380, 32, 64), (1415, 32, 64), (1445, 32, 64),
        (1465, 40, 64), (1485, 40, 64), (1500, 40, 64),
    ), 100)


def middle():
    cover_range(1500, 2100, (
        (1535, 40, 72), (1565, 40, 72), (1590, 40, 72), (1610, 40, 72),
        (1630, 40, 80), (1645, 40, 80), (1660, 40, 80), (1675, 40, 80),
        (1688, 40, 80), (1700, 40, 80), (1710, 40, 80), (1720, 40, 80),
        (1730, 40, 80), (1740, 40, 80), (1750, 40, 80), (1762, 40, 80),
        (1775, 40, 80), (1790, 40, 80), (1805, 40, 80), (1820, 40, 80),
        (1840, 40, 72), (1860, 40, 72), (1885, 40, 72), (1915, 40, 72),
        (1950, 40, 72), (1990, 40, 72), (2040, 40, 72), (2100, 40, 72),
    ), 95)


def long_end():
    cover_range(2100, 15000, (
        (2130, 40, 64), (2165, 40, 64), (2205, 40, 64), (2250, 32, 64),
        (2300, 32, 64), (2360, 32, 64), (2430, 32, 64), (2510, 32, 64),
        (2620, 32, 64), (2760, 32, 64), (2950, 32, 64), (3200, 32, 64),
        (3500, 24, 64), (3900, 24, 64), (4450, 24, 80), (5200, 24, 96),
        (6200, 24, 96), (7500, 24, 120), (9300, 24, 144), (11700, 24, 176),
        (15000, 24, 224),
    ), 100)
    assert count(Fraction(15), Fraction(309, 100), False, 38) >= 3
    print('PASS terminal half-line from 15', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    round_end()
    long_end()
    middle()
