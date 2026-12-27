"""Rational energy bounds with integer trace and divergence checks."""

from fractions import Fraction as F
from math import lcm
import numpy as np

D = 2**24


def sides(h, k):
    site = np.full(h.shape, -1, dtype=np.int32)
    site[h] = np.arange(h.sum())
    return np.roll(site, 1, k)[h], np.roll(site, -1, k)[h]


def local(f, k):
    return f.transpose(0, k + 1, (k + 1) % 3 + 1, (k + 2) % 3 + 1)


def divergence(j):
    n, _, _, p, _ = j.shape
    div = np.zeros((n, p, p, p), np.int64)
    for k in range(3):
        v = local(div, k)
        v += j[:, k, 1:]
        v[:, 0] -= j[:, k, 0]
    return div


def balance(h, j):
    # Fix the constant coefficient on each connected component.
    res = divergence(j)[:, 0, 0, 0].copy()
    neighbors = [sides(h, k) for k in range(3)]
    seen = set()
    for i in range(len(j)):
        if i in seen:
            continue
        seen.add(i)
        queue = [(i, -1, -1, -1)]
        for parent, *_ in queue:
            for k in range(3):
                for side in (0, 1):
                    child = int(neighbors[k][side][parent])
                    if child >= 0 and child not in seen:
                        seen.add(child)
                        queue.append((child, parent, k, side))
        for u, v, k, side in queue[:0:-1]:
            cur = res[u] if side else -res[u]
            j[u, k, 1 - side, 0, 0] += cur
            j[v, k, side, 0, 0] += cur
            res[v] += res[u]
        assert res[i] == 0


def repair(h, field):
    j = rounded(field)
    for k in range(3):
        left, right = sides(h, k)
        j[right < 0, k, 1] = 0
        j[:, k, 0] = 0
        j[right[right >= 0], k, 0] = j[right >= 0, k, 1]
    balance(h, j)
    div = divergence(j)
    for k in range(3):
        v = local(div, k)
        j[:, k, 2:] -= v[:, 1:]
        v[:, 1:] = 0
    return j


def rounded(field):
    assert np.max(np.abs(field)) < 2**14
    return np.rint(D * field).astype(np.int64)


def lift(f, axis):
    """Integrated Legendre to Legendre. Integer division is floor, also for negatives."""
    f = np.moveaxis(f, axis, -1)
    out = np.empty_like(f)
    denom = 2 * (2 * np.arange(2, f.shape[-1]) - 1)
    out[..., 0] = (f[..., 0] + f[..., 1]) // 2
    out[..., 1] = (f[..., 1] - f[..., 0]) // 2
    out[..., 2:] = f[..., 2:] // denom
    out[..., :-2] -= out[..., 2:]
    return np.moveaxis(out, -1, axis)


def norm_upper(v, error):
    """Upper bound for sum of squared norms before division by D^2."""
    z = np.abs(v) + error
    top = max(int(z.max()), 1)
    assert top <= 2**30
    step = min(len(z), 2**62 // (top * top))
    counts = np.zeros(z.shape[1:], object)
    for i in range(0, len(z), step):
        t = z[i : i + step]
        counts += (t * t).sum(axis=0).astype(object)
    L = lcm(*range(1, 2 * max(counts.shape), 2))
    for k, n in enumerate(counts.shape):
        weights = np.array([L // (2 * j + 1) for j in range(n)], object)
        counts *= weights.reshape([n if d == k else 1 for d in range(3)])
    return F(int(counts.sum()), L**3)


def bounded(a):
    assert a.dtype == np.int64 and int(a.max()) < 2**46 and int(a.min()) > -(2**46)


def check_upper(h, u, phase=None):
    bounded(u)
    p = u.shape[1] - 1
    assert p >= 2 and u.shape == (int(h.sum()), p + 1, p + 1, p + 1)
    energy = [F(0), F(0)]
    for k in range(3):
        q = local(u, k)
        _, right = sides(h, k)
        jump = q[right >= 0, 1] - q[right[right >= 0], 0]
        if k == 0:
            jump[:, :2, :2] -= D
        assert not jump.any(), (k, int(np.max(np.abs(jump))))
        grad = q[:, 1:].copy()
        grad[:, 0] -= q[:, 0]
        v = lift(lift(grad, 2), 3)
        if phase is None:
            energy[0] += norm_upper(v, 3)
        else:
            energy[0] += norm_upper(v[phase], 3)
            energy[1] += norm_upper(v[~phase], 3)
    unit = D**2 * h.size
    if phase is None:
        return energy[0] / unit
    return tuple(e / unit for e in energy)


def check_lower(h, j, phase=None):
    bounded(j)
    p = j.shape[-1]
    assert p >= 2 and j.shape == (int(h.sum()), 3, p + 1, p, p)
    assert not divergence(j).any()
    energy = [F(0), F(0)]
    for k in range(3):
        left, right = sides(h, k)
        assert not j[left < 0, k, 0].any() and not j[right < 0, k, 1].any()
        assert np.array_equal(j[right >= 0, k, 1], j[right[right >= 0], k, 0])
        v = lift(j[:, k], 1)
        if phase is None:
            energy[0] += norm_upper(v, 1)
        else:
            energy[0] += norm_upper(v[phase], 1)
            energy[1] += norm_upper(v[~phase], 1)
    q = j[:, 0, :, 0, 0]
    mean6 = sum(int(x) for x in (3 * q[:, 0] + 3 * q[:, 1] - q[:, 2]))
    assert mean6 > 0 and sum(energy) > 0
    unit = F(mean6**2, 36 * h.size)
    if phase is None:
        return unit / energy[0]
    return tuple(e / unit for e in energy)


def reconcile(h, field):
    # Rounding at the two copies of a trace can disagree by one integer.
    from hpower import mapping

    p = field.shape[1] - 1
    ix = mapping(h, p, False)
    u = rounded(field)
    offset = np.array([-D // 2, D // 2])[None, :, None, None]
    u[:, :2, :2, :2] -= offset
    on = np.min(np.indices((p + 1,) * 3), axis=0) < 2
    flat = np.empty(ix.max() + 1, np.int64)
    flat[ix.ravel()] = u[:, on].ravel()
    u[:, on] = flat[ix]
    u[:, :2, :2, :2] += offset
    return u


def run(p):
    from hpower import scalar, vector, samples, trial
    from check10 import scalar_symmetry, material, observations

    masks = material("iso10")
    observations(*masks)
    hv = list(samples())
    for high, h in zip(masks, hv):
        scalar_symmetry(high)
        assert set(zip(*np.where(~h))) == high and int(h.sum()) == 564
    bounds = []
    for dual in (False, True):
        kit = (vector if dual else scalar)(p)
        vals = []
        for h in hv:
            field = trial(h, p, dual, kit, verbose=False)
            if dual:
                q = check_lower(h, repair(h, field))
            else:
                q = check_upper(h, reconcile(h, field))
            print("lower" if dual else "upper", p, float(q), flush=True)
            vals.append(q)
            del field
        bounds.append(vals)
        del kit
    (ua, ub), (la, lb) = bounds
    print("B-A in", float(lb - ua), float(ub - la), flush=True)
    assert la <= ua < lb <= ub
    assert F(4, 100000) < lb - ua < ub - la < F(52, 100000)
    if p == 16:
        assert F("0.358951") < la <= ua < F("0.359073")
        assert F("0.359236") < lb <= ub < F("0.359346")
        assert F("0.000164") < lb - ua < ub - la < F("0.000393")
        assert F("1.00045") < lb / ua < ub / la < F("1.0011")
    return la, ua, lb, ub


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("--order", type=int, choices=[12, 16], default=12)
    run(cli.parse_args().order)
