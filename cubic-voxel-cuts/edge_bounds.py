"""Check mixed energies of an integer polynomial trial plus edge modes."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np

from edge_integrals import integerize, tables
from hpcheck import D, check_lower, check_upper

SCALE = 2**34


def incidences(h):
    """List by axis and then lexicographically by integer edge origin."""
    blocks = defaultdict(list)
    keys = []
    for k in range(3):
        for p in np.ndindex(h.shape):
            hit = []
            for s, t in product((1, -1), repeat=2):
                cell = list(p)
                for a, d in (((k + 1) % 3, s), ((k + 2) % 3, t)):
                    if d < 0:
                        cell[a] = (cell[a] - 1) % h.shape[a]
                hit.append((int(np.ravel_multi_index(tuple(cell), h.shape)), s, t))
            b = [bool(h.flat[i]) for i, s, t in hit]
            if b[0] == b[3] and b[1] == b[2] and b[0] != b[1]:
                for i, s, t in hit:
                    blocks[i].append((len(keys), k, s, t))
                keys.append((k, *p))
    return keys, blocks


def reflect(w, axis, integrated):
    """Turn polynomial coefficients around on a unit interval."""
    f = np.moveaxis(w, axis, 0).copy()
    f[1::2] *= -1
    if integrated:
        f[0], f[1] = -f[1].copy(), f[0].copy()
    return np.moveaxis(f, 0, axis)


def components(y, dual, edge):
    _, k, s, t = edge
    x, yaxis = (k + 1) % 3, (k + 2) % 3
    if dual:
        a = s * t * y[x]
        b = y[yaxis].transpose(2, 0, 1)
        if s < 0:
            a = reflect(a, 0, True)
            b = reflect(b, 0, False)
        if t < 0:
            a = reflect(a, 1, False)
            b = reflect(b, 1, True)
        return a, b
    a = s * y.transpose(x, yaxis, k)
    if s < 0:
        a = reflect(a, 0, True)
    if t < 0:
        a = reflect(a, 1, True)
    return a, a


def packed(T):
    same, pair, terms = T
    return (
        integerize(same),
        integerize(pair),
        [(integerize(A), integerize(B)) for A, B in terms],
    )


def extra(h, dual, y, alpha, amplitudes, cut=4):
    """Additional two phase energies before division by volume or squared mean."""
    p = y.shape[-1] if dual else y.shape[-1] - 1
    m = p if dual else p - 1
    keys, blocks = incidences(h)
    assert len(keys) == 60
    assert amplitudes.shape == (len(keys), m)
    assert amplitudes.dtype == np.int64
    z = amplitudes.astype(object)
    # Verify the arbitrary-precision matrix multiplication convention.
    assert type(z[0, 0]) is int
    flip = np.array([(-1) ** i for i in range(m)], object)
    result = []
    for high in (True, False):
        turn = high == dual
        (A, a), (B, b), C = packed(tables(p, dual, alpha, turn, cut))
        same = pair = 0
        mixed = [0, 0]
        for idx, edges in blocks.items():
            if bool(h.flat[idx]) != high:
                continue
            for e in edges:
                u = z[e[0]]
                same += u @ A @ u
                for l, (r, ((M, d), (N, f))) in enumerate(
                    zip(components(y[idx], dual, e), C, strict=True)
                ):
                    rows = r.reshape(-1, len(N)).astype(object)
                    mixed[l] += M.ravel() @ rows @ (N @ u)
            for e, g in combinations(edges, 2):
                if e[1] == g[1]:
                    continue
                if (g[1] - e[1]) % 3 == 2:
                    e, g = g, e
                i, k, s, t = e
                j, axis, v, w = g
                assert axis == (k + 1) % 3
                if t != v:
                    continue
                left = z[i] if w > 0 else flip * z[i]
                right = z[j] if s > 0 else flip * z[j]
                pair += (t * w if dual else s * v) * (left @ B @ right)
        assert all(type(u) is int for u in [same, pair, *mixed])
        norm = (F(same, a) + 2 * F(pair, b)) / SCALE**2
        assert norm >= 0
        cross = sum(F(u, d * f) for u, ((M, d), (N, f)) in zip(mixed, C, strict=True))
        result.append(norm + 2 * cross / (SCALE * D))
    return result


def certified(h, dual, poly, alpha, z, cut=4, verbose=False):
    full = np.ones_like(h)
    if dual:
        base = check_lower(full, poly, h.ravel())
        u = poly[:, 0, :, 0, 0]
        total = sum(int(x) for x in (3 * u[:, 0] + 3 * u[:, 1] - u[:, 2]))
        scale = F(total**2, 36 * D * D * h.size)
    else:
        base = check_upper(full, poly, h.ravel())
        scale = h.size
    additions = extra(h, dual, poly, alpha, z, cut)
    final = tuple(v + s / scale for v, s in zip(base, additions, strict=True))
    assert all(x > 0 for x in final)
    if verbose:
        print(
            "base", *map(float, base), "extra", *(float(x / scale) for x in additions)
        )
        print("bound", *map(float, final))
    return final


def build(h, p, dual, alpha, anchor, kit):
    from edge_modes import fit
    from hpcheck import reconcile, repair

    _, field, z = fit(h, p, dual, float(alpha), anchor, kit)
    full = np.ones_like(h)
    poly = (repair if dual else reconcile)(full, field)
    assert np.isfinite(z).all() and np.max(np.abs(z)) < 2**20
    amplitudes = np.rint(SCALE * z).astype(np.int64).reshape(60, -1)
    return poly, amplitudes


def run(anchors):
    from itertools import groupby

    from check10 import material, observations, scalar_symmetry
    from edge_modes import cache
    from hpower import samples
    from replay_edges import check, rows

    check()
    masks = material("iso10")
    observations(*masks)
    cells = list(samples())
    for h, mask in zip(cells, masks, strict=True):
        scalar_symmetry(mask)
        assert set(zip(*np.where(~h))) == mask
    selected = [r for r in rows() if not anchors or r[1] in anchors]
    if anchors and set(anchors) != {r[1] for r in selected}:
        raise ValueError("Unknown anchor.")
    for p, group in groupby(selected, key=lambda r: r[0]):
        batch = list(group)
        for dual, h in zip((False, True), cells, strict=True):
            kit = cache(p, dual)
            for _, anchor, alpha, left, right, coeff in batch:
                poly, z = build(h, p, dual, alpha, anchor, kit)
                result = certified(h, dual, poly, alpha, z)
                target = coeff[2:] if dual else coeff[:2]
                assert all(x <= y for x, y in zip(result, target, strict=True)), (
                    p,
                    anchor,
                    dual,
                    result,
                    target,
                )
                print(
                    "checked",
                    anchor,
                    "flux" if dual else "potential",
                    *map(float, result),
                    flush=True,
                )
                del poly, z
            del kit
    print("Checked both fields at", len(selected), "anchors.")


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "anchors", nargs="*", type=int, help="Optional subset of CSV anchor values."
    )
    run(cli.parse_args().anchors)
