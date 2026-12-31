"""Optional NumPy + SciPy search for trial fields. All proof inequalities use verify_field."""

from fractions import Fraction as F
from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, splu

from vertex_field import P26, SCALE, geometry, local_form, magnitude, star, verify_field


@lru_cache(maxsize=32)
def block(eps, h, alt):
    g = np.asarray(local_form(eps, h, alt), dtype=float)
    m = len(g) // 2
    # E,F,C -> E,F-E,C-E. B + (1-2s) D -> B+D, -D.
    x = np.eye(m)
    x[1:3, 0] = -1
    z = np.zeros_like(x)
    transform = np.block([[x, x], [z, -x]])
    return transform.T @ g @ transform


@lru_cache(maxsize=256)
def condense(eps, bits):
    labels, flags = star(bits)
    n = 26 + len(labels)
    t = np.zeros((2 * n, 2 * n))
    for h, c, f, g, a in flags:
        q = [g, f, c] + ([] if a is None else [a])
        ids = q + [n + i for i in q]
        t[np.ix_(ids, ids)] += block(eps, h, a is not None)
    offsets = np.array(P26 + [(0, 0, 0)] * len(labels)) * 0.5
    local = -np.linalg.solve(t[n:, n:], t[n:, :n])
    # Minimize over the correction D used only at this vertex.
    return t[:n, :n] + t[:n, n:] @ local, t[:n, :n], offsets, local


def propose(rank, eps, loads):
    return fit(geometry(rank), eps, loads)


def fit(mesh, eps, loads):
    """Solve once for any list of integral loadings. A rough solution also works."""
    for v in loads:
        magnitude(v)
    labels, obs = mesh
    size = len(labels)
    rr = []
    cc = []
    aa = []
    bb = []
    b = np.zeros((size, len(loads)))
    directions = np.asarray(loads).T
    for bits, records in obs.items():
        m, g, offsets, _ = condense(eps, bits)
        ids = np.asarray([j for _, j in records])
        nz = np.nonzero((m != 0) | (g != 0))
        rr.append(ids[:, nz[0]].ravel())
        cc.append(ids[:, nz[1]].ravel())
        aa.append(np.tile(m[nz], len(ids)))
        bb.append(np.tile(g[nz], len(ids)))
        np.add.at(b, ids, m @ offsets @ directions)
    i, j = np.concatenate(rr), np.concatenate(cc)

    def matrix(values):
        t = sparse.coo_matrix(
            (np.concatenate(values), (i, j)), shape=(size, size)
        ).tocsc()
        t.eliminate_zeros()
        return t[1:, 1:]  # Fix one potential to annihilate the constant mode.

    system = matrix(aa)
    pre = matrix(bb)
    lu = splu(pre, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.001)
    op = LinearOperator(pre.shape, lu.solve)
    v = np.zeros_like(b)
    for k in range(len(loads)):
        v[1:, k], status = cg(system, -b[1:, k], M=op, rtol=1e-8)
        if status or not np.isfinite(v[:, k]).all():
            raise RuntimeError(f"field search failed, status {status}")
    return v


def rounded(rank, eps, load, v):
    return quantize(geometry(rank), eps, load, v)


def quantize(mesh, eps, load, v):
    labels, obs = mesh
    keys = list(labels)
    periodic = {p: round(float(v[i]) * SCALE) for p, i in labels.items()}
    correction = {}
    for bits, records in obs.items():
        _, _, offsets, local = condense(eps, bits)
        ids = np.asarray([j for _, j in records])
        d = (v[ids] + offsets @ load) @ local.T
        for (vertex, idx), row in zip(records, d, strict=True):
            correction[vertex] = {
                keys[j]: round(float(x) * SCALE) for j, x in zip(idx, row, strict=True)
            }
    return periodic, correction


def bounds(rank, d, loads):
    eps = F(1, d)
    v = propose(rank, eps, loads)
    return [
        verify_field(rank, eps, load, *rounded(rank, eps, load, x))
        for load, x in zip(loads, v.T, strict=True)
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    # Homogeneous medium. The affine solution belongs to this space.
    for field in bounds(0, 1, [(1, 2, -3), (0, 1, 0)]):
        value = field.at(F(1))
        assert 1 <= value < 1 + F(1, 10**10)
        print("homogeneous", float(value))
