"""Insulating limit on the phase-interchanged pair. The trial search is in star10."""

from fractions import Fraction as F
import numpy as np
from numba import njit
from check10 import material, scalar_symmetry
from star10 import solve

D = 2**22


def squared(x):
    """Sum of squares. Bound before multiplication and again before block sums."""
    assert x.dtype == np.int64
    z = max(abs(int(x.min())), abs(int(x.max())), 1)
    assert z <= 2**30
    block = min(x.size, 2**62 // (z * z))
    return sum(map(int, np.add.reduceat((x * x).ravel(), np.arange(0, x.size, block))))


def upper(h):
    index, v = solve(h, False)
    assert np.max(np.abs(v)) < 1024
    u = np.rint(v * D).astype(np.int64)[index]
    del index, v
    for k in range(3):
        # Each restriction to a high/high face must agree at all four corners.
        flag = 4 >> k
        area = h & np.roll(h, -1, k)
        for i in range(8):
            if not i & flag:
                z = np.zeros_like(h, dtype=np.int64)
                z[h] = u[:, i]
                assert np.array_equal(np.roll(z, -1, k)[area], u[area[h], i + flag])
    u[:, 4:] += D
    total = sum(
        squared(u[:, i] - u[:, j]) for i in range(8) for j in range(i) if (i ^ j).bit_count() >= 2
    )
    return F(total, 12 * D**2 * h.size)


@njit
def balance(h, j, div):
    """Send integer defects to the roots of a periodic face spanning forest."""
    n = len(h)
    seen = np.zeros(h.shape, dtype=np.bool_)
    queue = np.zeros((h.size, 4), dtype=np.int32)
    for ix in range(n):
        for iy in range(n):
            for iz in range(n):
                if seen[ix, iy, iz] or not h[ix, iy, iz]:
                    continue
                seen[ix, iy, iz] = True
                queue[0, 0], queue[0, 1], queue[0, 2] = ix, iy, iz
                front, count = 0, 1
                while front < count:
                    x, y, z = queue[front, 0], queue[front, 1], queue[front, 2]
                    front += 1
                    for d in range(6):
                        step = 2 * (d % 2) - 1
                        k = d // 2
                        u = (x + (k == 0) * step) % n
                        v = (y + (k == 1) * step) % n
                        w = (z + (k == 2) * step) % n
                        if h[u, v, w] and not seen[u, v, w]:
                            seen[u, v, w] = True
                            queue[count, 0], queue[count, 1] = u, v
                            queue[count, 2], queue[count, 3] = w, d
                            count += 1
                for i in range(count - 1, 0, -1):
                    x, y, z, d = queue[i, 0], queue[i, 1], queue[i, 2], queue[i, 3]
                    step = 2 * (d % 2) - 1
                    k = d // 2
                    u = (x - (k == 0) * step) % n
                    v = (y - (k == 1) * step) % n
                    w = (z - (k == 2) * step) % n
                    cur = div[x, y, z]
                    if step == 1:
                        j[k, u, v, w] += cur
                    else:
                        j[k, x, y, z] -= cur
                    div[u, v, w] += cur


def lower(h):
    index, phi = solve(h, True)
    p = phi[index]
    del index, phi
    p[:, 0] -= 0.5
    p[:, 1] += 0.5
    total = p.sum(axis=1)
    j = np.zeros((3,) + h.shape, dtype=np.int64)
    for k in range(3):
        flux = 2 * p[:, 2 * k] + 4 * p[:, 2 * k + 1] - total
        assert np.max(np.abs(flux)) * D < 2**30
        j[k, h] = np.rint(flux * D).astype(np.int64)
        j[k, ~np.roll(h, -1, k)] = 0
    del p, total
    assert 12 * h.size * 2**30 < 2**62

    def divergence():
        return sum(f - np.roll(f, 1, k) for k, f in enumerate(j))

    balance(h, j, divergence())
    assert np.max(np.abs(j)) <= 2**29
    assert not np.any(divergence())
    mean = int(j[0].sum())
    energy6 = 0
    for k, right in enumerate(j):
        left = np.roll(right, 1, k)
        assert not right[~h].any() and not left[~h].any()
        energy6 += squared(left) + squared(right) + squared(left + right)
    assert mean > 0 and energy6 > 0
    return F(6 * mean**2, h.size * energy6)


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    out = []
    for k, high in enumerate(material("iso10")):
        scalar_symmetry(high)
        h = np.ones((10,) * 3, dtype=bool)
        h[tuple(zip(*high))] = False
        h = np.repeat(np.repeat(np.repeat(h, 12, axis=0), 12, axis=1), 12, axis=2)
        assert h.sum() == 564 * 12**3
        up = upper(h)
        print(k, "upper", float(up), flush=True)
        lo = lower(h)
        print(k, "lower", float(lo), flush=True)
        assert F(3574, 10000) < lo <= up < F(3608, 10000)
        out.append((lo, up))
    assert max(t[1] for t in out) < F(101, 100) * min(t[0] for t in out)
    print("The two phase-interchanged insulating-limit conductivities differ by < 1%.")


if __name__ == "__main__":
    check()
