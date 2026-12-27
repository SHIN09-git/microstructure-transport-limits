"""Winding checks and one-point discrimination for the scalar sample."""
from itertools import product
from check10 import material, CELL
from rays import small, plus, cross


def pieces(mask, degree):
    directions = [v for v in product((-1, 0, 1), repeat=3)
                  if 0 < sum(map(abs, v)) <= degree]
    unseen = set(mask)
    components = []
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        coords = {root: root}
        queue = [root]
        winds = set()
        for p in queue:
            for v in directions:
                t = plus(coords[p], v)
                q = tuple(x % 10 for x in t)
                if q not in mask:
                    continue
                if q not in coords:
                    coords[q] = t
                    unseen.remove(q)
                    queue.append(q)
                else:
                    cycle = tuple((x-y)//10 for x, y in zip(t, coords[q]))
                    if any(cycle):
                        winds.add(cycle)
        components.append((queue, winds))
    return sorted(components, key=lambda pair: -len(pair[0]))


def check():
    a, b = material("iso10")
    fa, fb = pieces(a, 1), pieces(b, 1)
    eb = pieces(b, 2)
    assert [len(v) for v, _ in fa] == [432]+[1]*4
    assert [len(v) for v, _ in fb] == [192, 80, 80, 80]+[1]*4
    assert [len(v) for v, _ in eb] == [192, 80, 80, 80, 4]
    assert not any(w for _, w in eb)
    assert {(1, 0, 0), (0, 1, 0), (0, 0, 1)} <= fa[0][1]
    print("Face-winding component in A", len(fa[0][0]), "voxels.")
    print("Cycles in a spanning-tree basis:", sorted(fa[0][1]))
    print("B has no winding even with edge contacts.")
    assert (a ^ b) == set(small())
    # One additional projection. The largest line discrepancy does not use wrapping.
    d = (2, 1, 0)
    fibres = {}
    for p in CELL:
        fibres.setdefault(cross(p, d), []).append(p)
    sizes = {key: sum(int(p in a)-int(p in b) for p in points)
             for key, points in fibres.items()}
    key = max(sizes, key=lambda k: abs(sizes[k]))
    print("Angle (2,1,0): max centre-line count difference", sizes[key], fibres[key])
    print("A specified changed site is", min(a ^ b), "A high?", min(a ^ b) in a)
    # Physical rays for (2,1,0). At each vertex intercept a=p/2, the ray spends
    # unit x-length in one voxel per column, except the parts outside the cube.
    def count(mask, p, z):
        return sum((x, (x+p)//2, z) in mask for x in range(10))
    dif = {(p, z): count(a, p, z)-count(b, p, z)
           for p, z in product(range(-10, 21), range(10))}
    assert max(map(abs, dif.values())) == dif[5, 4] == 4
    assert count(a, 5, 4) == 4 and count(b, 5, 4) == 0
    assert [[count(mask, j, 4) for j in (4, 5, 6)] for mask in (a, b)] == [[5, 4, 5], [2, 0, 2]]
    print("Chord differences in units of sqrt(5)/2 at adjacent y-intercept knots:",
          [dif[j, 4] for j in (4, 5, 6)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
