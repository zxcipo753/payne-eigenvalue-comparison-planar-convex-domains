"""Convex bodies between a triangle or parallelogram and its midpoint ellipse."""
from verify_central import cutoff, verify_cover


def verify():
    left = 1500
    cover = []
    for right in (1550, 1580, 1605, 1625, 1640, 1655, 1668, 1680, 1690, 1700,
                  1710, 1720, 1730, 1740, 1750, 1760, 1772, 1785, 1800, 1818,
                  1840, 1865, 1895, 1930, 1970, 2025, 2100):
        assert left < right
        cover.append((left, right, cutoff(left, 2, 100), 120, 96))
        left = right
    assert left == 2100
    verify_cover(cover, 2, 6, 100)


def parallelograms():
    left = 1500
    cover = []
    for right in (1550, 1585, 1610, 1630, 1645, 1658, 1670, 1680, 1690,
                  1698, 1706, 1714, 1722, 1730, 1738, 1746, 1755, 1765,
                  1777, 1790, 1805, 1825, 1850, 1885, 1930, 1990, 2100):
        assert left < right
        cover.append((left, right, cutoff(left, 2, 100), 192, 72))
        left = right
    assert left == 2100
    verify_cover(cover, 2, 9, 100)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
    parallelograms()
