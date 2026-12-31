"""Rebuild the voxel atlas from the witnesses used by the proofs.

No geometry is fitted to an illustration. Paths run through face-neighbours
of the high phase and end at the specified periodic image of their start.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path

import local_windows
import triple
from four_paths import ACTIVE, POINTS, N, components, high, rank_family
from readout import COMPACT, SINGLE, fixed, index, layer, surface
from same_pairs import observations, shifted
from spot import weights
from triple_size import construct, delta, rotate
from voxel_data import DIRECTIONS

HERE = Path(__file__).parent
MOTIF = ((0, 0, 0), (2, 0, 0), (1, 1, 0), (1, 1, 1))
MOVES = tuple(t for t in product((-1, 0, 1), repeat=3) if sum(map(abs, t)) == 1)


def translated_three():
    q = tuple(int(i in (14, 16, 22, 26)) for i in range(27))
    t = (1, 1, 1)
    a, free = construct(delta(q), t)
    assert a.bit_count() == 468 and len(free) == 66
    p = shifted(12, POINTS, index(t))
    b = rotate(a, p)
    c = rotate(b, p)
    return (a, b, c)


def families():
    return {
        "W73": local_windows.pair(),
        "R": tuple(rank_family()),
        "F1": local_windows.pair("F1"),
        "T55": triple.pair(55),
        "T29": triple.pair(29),
        "T41": triple.pair(41),
        "L": translated_three(),
    }


def projection(mask, d):
    i = d.index(1)

    def detector(p):
        return tuple(p[j] - p[i] * d[j] for j in range(3) if j != i)

    assert all(d[j] == 0 for j in range(i))
    return Counter(map(detector, mask))


def path(largest, axis):
    """Shortest positive unit winding in this component, in the infinite lift."""
    step = tuple(N * int(i == axis) for i in range(3))
    best = None

    def within(p):
        return tuple(x % N for x in p) in largest

    for start in sorted(v for v in largest if v[axis] == 0):
        # Every unit winding crosses the plane x_axis=0 mod N and can be re-rooted there.
        end = tuple(x + y for x, y in zip(start, step, strict=True))
        cost = len(best) - 1 if best else 6 * len(largest) + 1
        visited = {start: None}
        queue = [(start, 0)]
        for p, dist in queue:
            if end in visited:
                break
            for dx, dy, dz in MOVES:
                q = (p[0] + dx, p[1] + dy, p[2] + dz)
                if q in visited:
                    continue
                if (
                    dist + 1 + sum(abs(x - y) for x, y in zip(q, end, strict=True))
                    >= cost
                ):
                    continue
                if not within(q):
                    continue
                visited[q] = p
                queue.append((q, dist + 1))
        if end in visited:
            best = [end]
            while best[-1] != start:
                best.append(visited[best[-1]])
            best.reverse()
    assert best and all(within(p) for p in best)
    assert all(
        sum(abs(a - b) for a, b in zip(u, v, strict=True)) == 1
        for u, v in pairwise(best)
    )
    assert tuple(b - a for a, b in zip(best[0], best[-1], strict=True)) == step
    return best


def chord(ray):
    start = F(0)
    for p, w in weights(ray, 12).items():
        yield start, start + w, p
        start += w
    assert start == 12


def describe(key, rows):
    observations(12, rows)
    masks = [high(a) for a in rows]
    for u in DIRECTIONS:
        assert all(projection(h, u) == projection(masks[0], u) for h in masks[1:])
    out = []
    for i, (a, mask) in enumerate(zip(rows, masks, strict=True)):
        groups = components(mask)
        big = groups[0][0]
        rank = i if key == "R" else 3 * i if key != "L" else None
        paths = {} if rank is None else {"xyz"[j]: path(big, j) for j in ACTIVE[rank]}
        name = (key + str(i)) if len(rows) != 2 else key + "_" + str(rank)
        entry = {
            "name": name,
            "mask": f"{a:0432x}",
            "rank": rank,
            "components": len(groups),
            "maxSize": len(big),
            "paths": paths,
        }
        out.append(entry)
        print(
            name,
            "volume",
            len(mask),
            "winding paths",
            {k: len(v) - 1 for k, v in paths.items()},
            flush=True,
        )
    return out


def pack(points):
    return f"{sum(1 << index(p) for p in points):0432x}"


def payload():
    groups = {k: describe(k, v) for k, v in families().items()}
    return {
        "groups": groups,
        "directions": DIRECTIONS,
        "motif": MOTIF,
        "box": [pack(fixed(missing=i)) for i in range(192)],
        "skin": [pack(surface(missing=i)) for i in range(36)],
        "sheet": [pack(layer(i)) for i in range(1, 11)],
        "single": pack([SINGLE]),
        "compact": pack(COMPACT),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    payload()
