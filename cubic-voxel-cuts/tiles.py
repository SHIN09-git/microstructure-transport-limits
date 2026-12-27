"""Two integer cubical templates. Coordinates are fine voxel indices, x first."""
from collections import deque
from itertools import product


def axis(i, h):
    """Return side (A=0/B=1), distance to the nearer symmetry plane and rod tag."""
    if not 0 <= i < 4*h or h < 5:
        raise ValueError("Need h >= 5 and 0 <= i < 4h.")
    j = min(i, 4*h-1-i)
    side = int(j >= h)
    d = min(j, 2*h-1-j)
    return side, d, (1-side if d in (0, 3) else None)


def paint(tags, bit):
    """Use all three axis tags. A tag of None is outside both rod families."""
    rods = [r for _, _, r in tags]
    for c in (0, 1):
        if rods.count(c) >= 2:
            return c
    screens = [(s, d) for s, d, _ in tags if d in (1, 2)]
    nb = sum(s for s, d, r in tags)
    if not screens:
        return int(nb >= 2) if any(d == 0 for _, d, _ in tags) else bit
    if len({s for s, _ in screens}) == 1:
        return screens[0][0]
    # Crossing screens. Both incident voxels on any screen face are opposite.
    parity = sum(d-1 for _, d in screens) % 2
    return parity ^ int(nb >= 2) ^ int(any(d >= 3 for _, d, _ in tags))


def tile(h, bit):
    tags = [axis(i, h) for i in range(4*h)]
    return {p: paint(tuple(tags[i] for i in p), bit)
            for p in product(range(4*h), repeat=3)}


def count_variable(h):
    m = 4*h-12
    return m**3-24*m+32


def component(values, c):
    """One ordinary, non-wrapped, six-neighbor component."""
    root = next(p for p in values if values[p] == c)
    seen = {root}
    queue = deque([root])
    while queue:
        p = queue.popleft()
        for i, step in product(range(3), (-1, 1)):
            q = p[:i]+(p[i]+step,)+p[i+1:]
            if values.get(q) == c and q not in seen:
                seen.add(q)
                queue.append(q)
    return seen


def check_scaffold(values, h):
    """Check symmetry generators, connectivity, straight lines and matching cuts."""
    n = 4*h
    assert len(values) == n**3
    for p, c in values.items():
        x, y, z = p
        assert c in (0, 1)
        assert values[y, x, z] == values[y, z, x] == values[n-1-x, y, z] == c
    for c in (0, 1):
        assert len(component(values, c)) == sum(t == c for t in values.values())
        band = [i for i in range(n) if axis(i, h)[2] == c]
        assert len(band) == 4
        for dim in range(3):
            def coord(i, j, k):
                return (j, k)[:dim]+(i,)+(j, k)[dim:]
            paths = set(product(band, repeat=2))
            for j, k in paths:
                assert all(values[coord(i, j, k)] == c for i in range(n))
            for left in ((1, n-3) if c == 1 else (n//2-3, n//2+1)):
                edges = {(j, k) for j, k in product(range(n), repeat=2)
                         if values[coord(left, j, k)] == values[coord(left+1, j, k)] == c}
                assert edges == paths


def check_pair(h):
    n = 4*h
    a, b = tile(h, 0), tile(h, 1)
    for values in (a, b):
        check_scaffold(values, h)
    for p in a:
        q = tuple((i+n//2) % n for i in p)
        assert a[p] + b[q] == 1
        assert a[p] <= b[p]
        if a[p] != b[p]:
            assert all(3 <= i < n-3 for i in p)
    v = count_variable(h)
    assert sum(b.values())-sum(a.values()) == v
    assert 2*sum(a.values()) == n**3-v
    print(f"{n}^3: high counts {sum(a.values())}, {sum(b.values())}, "
          f"{v} variable, connected, 16 paths = 16 edges per phase and axis")


def control():
    # Check the mixed-screen rule matters by flipping one site on a certified cut.
    x = tile(5, 1)
    p = next((1, j, k) for j, k in product(range(20), repeat=2)
             if x[1, j, k] == 0 and x[2, j, k] == 1)
    x[p] = 1
    assert sum(x[1, j, k]*x[2, j, k] for j, k in product(range(20), repeat=2)) == 17


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for h in (5, 6, 8, 12):
        check_pair(h)
    control()
    print("One deliberately opened face gives 17 edges at that plane.")
