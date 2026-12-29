"""Enclose the cubic and quartic coefficients without small differences."""

from fractions import Fraction as F

import numpy as np

from check10 import material, observations, scalar_symmetry
from edge_modes import cache
from hpcheck import (
    D,
    bounded,
    divergence,
    lift,
    local,
    norm_upper,
    reconcile,
    repair,
    sides,
)
from hpower import samples
from wedge import root

SCALE = 8
UNIT = D * SCALE


def search(full, signs, p, dual, kit):
    """Three approximate projected iterates. Only feasibility enters the proof."""
    S, drive, reconstruct, ix, inv = kit
    affine = np.zeros((p + 1,) * 3)
    affine[:2, :2, :2] = np.array([-0.5, 0.5])[:, None, None]
    t0 = drive
    if dual:
        faces = np.zeros((3, 2, p, p))
        faces[0, :, 0, 0] = [-0.5, 0.5]
        faces[1, :, 0, 1] = 0.5
        faces[2, :, 1, 0] = 0.5
        t0 = faces.ravel()
        assert abs(S @ t0 - drive).max() < 1.0e-8

    def merge(z):
        return np.bincount(ix.ravel(), z.ravel())

    weight = 1 / np.bincount(ix.ravel())

    def pre(y):
        return weight * merge((y * weight)[ix] @ inv.T)

    prev = t0[None]
    result = []
    for _ in range(3):
        v = signs[:, None] * prev
        r = merge(v @ S.T)
        x = np.zeros_like(r)
        d = pre(r)
        value = base = d @ r
        for _ in range(300):
            y = merge(d[ix] @ S.T)
            alpha = value / (y @ d)
            x += alpha * d
            r -= alpha * y
            z = pre(r)
            fresh = r @ z
            if fresh < base * 1.0e-16:
                break
            d = z + (fresh / value) * d
            value = fresh
        if dual:
            prev = v - x[ix]
            # The local flux reconstruction already adds the constant drive.
            result.append(repair(full, reconstruct(prev - t0)))
        else:
            prev = x[ix]
            result.append(
                reconcile(full, reconstruct(prev) + affine)
                - (affine * D).astype(np.int64)
            )
    return result


def feasible(full, p, us, js):
    n = full.size
    assert full.dtype == bool and full.ndim == 3 and full.all() and p >= 2
    assert len(us) == len(js) == 3
    for u in us:
        bounded(u)
        assert u.shape == (n, p + 1, p + 1, p + 1)
        for k in range(3):
            v = local(u, k)
            assert np.array_equal(v[:, 1], v[sides(full, k)[1], 0])
    for j in js:
        bounded(j)
        assert j.shape == (n, 3, p + 1, p, p)
        assert not divergence(j).any()
        for k in range(3):
            assert np.array_equal(j[:, k, 1], j[sides(full, k)[1], k, 0])


def component(a, k, dual):
    """Put both types of field in the same (normal, tangent, tangent) basis."""
    p = a.shape[-1] if dual else a.shape[-1] - 1
    out = np.zeros((len(a), p + 1, p + 1, p + 1), np.int64)
    if dual:
        out[:, :, :p, :p] = lift(a[:, k] * SCALE, 1)
    else:
        v = local(a, k)
        grad = v[:, 1:].copy()
        grad[:, 0] -= v[:, 0]
        out[:, :p] = lift(lift(grad * SCALE, 2), 3)
    return out


def norms(v, err):
    """Both sides of the squared norm, before dividing by cell count and UNIT^2."""
    return (norm_upper(np.maximum(abs(v) - err, 0), 0), norm_upper(v, err))


def enclose(signs, p, full, us, js):
    feasible(full, p, us, js)
    assert signs.shape == (full.size,) and signs.dtype == np.int64
    assert np.all((signs == 1) | (signs == -1))
    den = full.size * UNIT**2
    mask = signs == 1
    b = signs[:, None, None, None]
    l = u = eps2 = res2 = hl = hu = rho2 = F(0)
    for k in range(3):
        g, h, k3 = (component(a, k, False) for a in us)
        s, w, w3 = (component(a, k, True) for a in js)
        e = np.zeros((1, p + 1, p + 1, p + 1), np.int64)
        if k == 0:
            e[0, 0, 0, 0] = UNIT
        # f, z, r represent F, 2W, 2R. Gradient and flux lift errors
        # are 3 and 1 per coefficient, respectively, in units 1/UNIT.
        f = b * e - g - s
        z = b * e + g - s
        q = e - w
        r = b * z - 2 * (h + q)
        eps2 += norm_upper(f, 4)
        res2 += norm_upper(r, 12)
        # q3 models Q b H = (Q b)^3 e - Q b e.
        q3 = w3 - s
        rho2 += norm_upper(b * h - k3 - q3, 8)
        for sign, v, err in [
            (1, z, 4),
            (-1, b * z - 2 * h, 10),
            (1, f + (k3 - q3), 9),
            (-1, f - (k3 - q3), 9),
        ]:
            lo, hi = norms(v, err)
            hl += lo if sign > 0 else -hi
            hu += hi if sign > 0 else -lo
        for sign, v, err in [
            (1, z[mask], 4),
            (-1, z[~mask], 4),
            (1, f + (h - q), 8),
            (-1, f - (h - q), 8),
        ]:
            lo, hi = norms(v, err)
            l += lo if sign > 0 else -hi
            u += hi if sign > 0 else -lo
    eps2 /= 4 * den
    res2 /= 4 * den
    err = eps2 + 2 * root(eps2 * res2)
    radius = root(eps2) + root(res2)
    err4 = 2 * root(eps2 * rho2 / den)
    low = hl / (4 * den) - err4
    high = hu / (4 * den) + err4 + radius**2
    print(
        "eps^2, res^2, center width, error:",
        float(eps2),
        float(res2),
        float((u - l) / (4 * den)),
        float(err),
        flush=True,
    )
    return l / (4 * den) - err, u / (4 * den) + err, low, high


def measure(p):
    pair = material("iso10")
    observations(*pair)
    masks = list(samples())
    full = np.ones((10,) * 3, bool)
    kits = [cache(p, dual) for dual in (False, True)]
    results = []
    for name, sites, mask in zip("AB", pair, masks, strict=True):
        scalar_symmetry(sites)
        assert mask.shape == full.shape and set(zip(*np.where(~mask))) == sites
        signs = 1 - 2 * mask.ravel().astype(np.int64)
        v = enclose(
            signs,
            p,
            full,
            *(search(full, signs, p, dual, kit) for dual, kit in enumerate(kits)),
        )
        results.append(v)
        print(name, "M(0), ||P b G||^2:", *map(float, v), flush=True)
    (al, au, xl, xu), (bl, bu, yl, yu) = results
    print("cubic", p, float((al - bu) / 8), float((au - bl) / 8), flush=True)
    print("difference of squared norms", float(xl - yu), float(xu - yl), flush=True)
    print(
        "quartic",
        float((bl - au + (yl - xu) / 2) / 8),
        float((bu - al + (yu - xl) / 2) / 8),
        flush=True,
    )
    return results


def run(p=16):
    if not __debug__:
        raise RuntimeError("Run without -O.")
    (al, au, xl, xu), (bl, bu, yl, yu) = measure(p)
    cubic = ((al - bu) / 8, (au - bl) / 8)
    quartic = ((bl - au + (yl - xu) / 2) / 8, (bu - al + (yu - xl) / 2) / 8)
    assert F(".0012638") < cubic[0] <= cubic[1] < F(".0012815")
    assert F("-.0008334") < quartic[0] <= quartic[1] < F("-.0007915")
    assert F(".083175") < xl <= xu < F(".083370")
    assert F(".090539") < yl <= yu < F(".090733")
    if p == 20:
        assert F(".0012686") < cubic[0] <= cubic[1] < F(".0012767")
        assert F("-.0008223") < quartic[0] <= quartic[1] < F("-.0008026")
        assert F(".0009087") < (yl - xu) / 8 <= (yu - xl) / 8 < F(".0009321")
    return xl, xu, yl, yu


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", choices=[16, 20], type=int, default=16)
    run(parser.parse_args().order)
