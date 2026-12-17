"""Independent exhaustive check of the general contact-bin pruning."""
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
from verify_central import build


GRID = 10**6


def dot(first, second):
    return first[0]*second[0]+first[1]*second[1]


def cross(first, second):
    return first[0]*second[1]-first[1]*second[0]


def pole(first, last):
    determinant = cross(first, last)
    assert determinant > 0
    def component(delta):
        magnitude = abs(delta)*GRID*(GRID-8)//determinant
        return -magnitude if delta < 0 else magnitude
    point = component(last[1]-first[1]), component(first[0]-last[0])
    assert cross(first, point) > 0 and cross(point, last) > 0
    for end in first, last:
        assert dot(point, end)**2 <= GRID**2*dot(end, end)
    return point


def check(size, normals, roots):
    for pos, point in enumerate(normals):
        assert (GRID-4)**2 <= dot(point, point) <= GRID**2
        assert cross(point, normals[(pos+1)%size]) > 0
        assert normals[-pos] == (point[0], -point[1])
        assert normals[(pos+size//2)%size] == (-point[0], -point[1])
        if pos <= size//4:
            assert min(point) >= 0
    expanded = set()
    for root in roots:
        assert 3 <= len(root) <= 5 and len(set(root)) == len(root)
        assert min(root) >= 0 and max(root) < size
        for shift in (0, size//2):
            expanded.add(tuple(sorted((shift+pos)%size for pos in root)))
            expanded.add(tuple(sorted((shift-pos-1)%size for pos in root)))
    gaps = {}
    for prev in range(size):
        for curr in range(size):
            length = (curr-prev-1)%size
            if not length:
                gaps[prev, curr] = None
                continue
            stop = (prev+1+min(length, 3*size//8))%size
            point = pole(normals[(prev+1)%size], normals[stop])
            gaps[prev, curr] = point if dot(point, point) <= 4*GRID**2 else False

    def impossible(occupied):
        points = []
        for pos, curr in enumerate(occupied):
            point = gaps[occupied[pos-1], curr]
            if point is False:
                return True
            if point is not None:
                for other in points:
                    if dot(point, other) < -2*GRID**2:
                        return True
                points.append(point)
        return False

    checked = 0
    retained = 0
    for count in range(1, 6):
        for occupied in combinations(range(size), count):
            checked += 1
            if impossible(occupied):
                continue
            retained += 1
            assert any(sub in expanded for width in range(3, count+1) for sub in combinations(occupied, width))
    print('PASS', size, 'bins:', checked, 'occupations,', retained, 'requiring coverage,', len(roots), 'roots')


def verify():
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / 'contacts'
        build(Path(__file__).resolve().parent, exe, 'verify_contacts.cpp')
        rows = iter(subprocess.check_output([str(exe)], text=True).splitlines())
    def read():
        return tuple(map(int, next(rows).split()))
    for size, count in ((24, 152), (32, 745), (40, 2883)):
        assert read() == (size, count)
        check(size, [read() for _ in range(size)], [read() for _ in range(count)])
    assert not list(rows)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    verify()
