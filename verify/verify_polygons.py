"""All convex polygons with at most five sides at the second index, four at the fourth."""
from fractions import Fraction
from verify_central import count, cutoff, verify_cover


def check(start, end, stops, index, factor, sides):
    left = start
    cover = []
    for right in stops:
        assert left < right
        cells = max(64, (right+79)//100)
        cover.append((left, right, cutoff(left, index, factor), 16, cells))
        left = right
    assert left == end
    if start == 1000:
        assert count(Fraction(end, 1000), Fraction(309, factor), False, 40) > index
        print('PASS terminal half-line at', end, 'thousandths', flush=True)
    verify_cover(cover, index, sides, factor)


def second_four_sides():
    check(1000, 20000, (
        1100, 1200, 1300, 1400, 1480, 1550, 1610, 1660, 1700, 1740,
        1780, 1830, 1890, 1960, 2050, 2150, 2300, 2500, 2750, 3050,
        3400, 3800, 4300, 5000, 5800, 6800, 8100, 9700, 11600, 13900,
        16600, 20000), 2, 105, 4)


def fourth_four_sides():
    check(1000, 26000, (
        1025, 1060, 1120, 1200, 1300, 1400, 1490, 1570, 1650, 1730,
        1800, 1870, 1950, 2050, 2160, 2300, 2500, 2680, 2840, 2990,
        3130, 3260, 3400, 3570, 3770, 4000, 4300, 4680, 5120, 5700,
        6400, 7300, 8400, 9700, 11200, 13000, 15100, 17500, 20100,
        23000, 26000), 4, 101, 4)


def second_five_sides():
    check(1500, 2100, (1560, 1610, 1660, 1700, 1740, 1780, 1830, 1890, 1950,
                        2020, 2100), 2, 100, 5)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    second_four_sides()
    fourth_four_sides()
    second_five_sides()
