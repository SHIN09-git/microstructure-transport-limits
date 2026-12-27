"""Small reversible steps on 48 flat patches. Integer box grid, no voxel arrays."""
from itertools import product, permutations
from tiles import axis, paint, component, check_scaffold
from fractions import Fraction


def baseline():
    tags = [axis(i, 5) for i in range(20)]
    def color(x):
        group = tuple(tags[i] for i in x)
        return paint(group, int(sum(s for s, d, _ in group) >= 2))
    return {p: color(p) for p in product(range(20), repeat=3)}


def patch_boxes(m):
    """Units are t=1/(2m). Each entry contains the two neighboring 1 x 2 x 2 bricks."""
    if m < 4:
        raise ValueError("Use integer m >= 4.")
    D, L = 2*m, 40*m
    result = {}
    for perm, sign in product(permutations(range(3)), product((-1, 1), repeat=3)):
        def transform(p):
            return tuple(p[i] if s == 1 else L-p[i] for i, s in zip(perm, sign))
        center = (5*D, 9*m, 11*m)
        key = transform(center)
        assert key not in result
        pair = []
        for c in (0, 1):
            a = transform((center[0]+c-1, center[1]-1, center[2]-1))
            b = transform((center[0]+c, center[1]+1, center[2]+1))
            pair.append(tuple((min(x, y), max(x, y)) for x, y in zip(a, b)))
        result[key] = pair
    assert len(result) == 48
    for p, pair in result.items():
        assert tuple((i+L//2) % L for i in p) in result
        assert all(p == q or max(abs(i-j) for i, j in zip(p, q)) >= m for q in result)
        for c, brick in enumerate(pair):
            assert all(2*D < a < b < 18*D for a, b in brick)
    return result


def refine(m, base):
    D = 2*m
    boxes = patch_boxes(m)
    boundaries = sorted(set(range(0, 20*D+1, D)) |
                        {u for pair in boxes.values() for brick in pair
                         for segment in brick for u in segment})
    widths = [b-a for a, b in zip(boundaries, boundaries[1:])]
    n = len(widths)
    coord = [x//D for x in boundaries[:-1]]
    grid = {(i, j, k): base[coord[i], coord[j], coord[k]]
            for i, j, k in product(range(n), repeat=3)}
    volumes = []
    for phase in (0, 1):
        y = grid.copy()
        change = 0
        for pair in boxes.values():
            ranges = [range(boundaries.index(a), boundaries.index(b))
                      for a, b in pair[1-phase]]
            for i, j, k in product(*ranges):
                assert y[i, j, k] == 1-phase
                y[i, j, k] = phase
                change += widths[i]*widths[j]*widths[k]
        assert change == 48*4
        for c in (0, 1):
            assert len(component(y, c)) == sum(v == c for v in y.values())
        vol = 0
        for (i, j, k), v in y.items():
            assert y[j, k, i] == y[j, i, k] == y[n-1-i, j, k] == v
            vol += v*widths[i]*widths[j]*widths[k]
        for c, edge in [(1, 2*D), (0, 8*D)]:
            a = boundaries.index(edge)
            cut = sum(widths[j]*widths[k] for j, k in product(range(n), repeat=2)
                      if y[a-1, j, k] == y[a, j, k] == c)
            assert cut == 16*D*D
            bands = [i for i in range(n) if axis(coord[i], 5)[2] == c]
            assert all(y[i, j, k] == c for i in range(n) for j, k in product(bands, repeat=2))
        volumes.append(Fraction(vol, (20*D)**3))
        if phase == 0:
            first = y
    assert sum(volumes) == 1
    assert all(first[i, j, k] + y[(i+n//2) % n, (j+n//2) % n, (k+n//2) % n] == 1
               for i, j, k in y)
    print(f"t=1/{D}, {20*D}^3 voxels via {n}^3 boxes. High fractions",
          *map(str, volumes), "cut 1/25 in each case.")


def check_map():
    """Coordinates (normal, radius), in units of half the step thickness."""
    def det(o, a, b):
        return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    for seam in ([(0, 0), (0, 1), (0, 2), (0, 4)],
                 [(-2, 0), (-2, 2), (0, 2), (0, 4)]):
        for o, polygon in (((-3, 3), [(-4, 0), *seam, (-4, 4)]),
                           ((2, 1), [(4, 4), *reversed(seam), (4, 0)])):
            triangles = [det(o, a, b) for a, b in zip(polygon, polygon[1:]+polygon[:1])]
            assert all(v > 0 for v in triangles)
    print("Both polygon fans have positive triangle determinants, before and after.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    base = baseline()
    assert sum(base.values()) == 4000
    check_scaffold(base, 5)
    check_map()
    for size in (4, 6, 32):
        refine(size, base)
