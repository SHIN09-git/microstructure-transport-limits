"""Count complementary pairs after the class reduction in tetra.py.

The 64 odd coefficients come in pairs interchanged by reflecting one axis.
The 32 half differences are ternary. Equal entries of a pair are free signs.
"""

from collections import Counter
from math import comb

import numpy as np

from tetra import BASE, COORD, P, basis, echelon
from triple import layout


def equations():
    d, b = basis()
    reps = layout()[-1]
    assert all(
        reps[i][:-1] == reps[i + 1][:-1] and reps[i][-1] == 0 and reps[i + 1][-1] == 1
        for i in range(0, 64, 2)
    )
    idx = np.flatnonzero(d)

    def shift(k):
        return (COORD[idx] + k) % 12 @ BASE

    coeff = np.array([d[idx] @ (b[shift(k)] + b[shift(-k)]) for k in COORD])
    assert np.array_equal(coeff[:, ::2], -coeff[:, 1::2])
    mat = coeff[:, ::2]
    R, piv = echelon(mat)
    R[R > P // 2] -= P
    # These are integer identities. Independence modulo 13 implies
    # independence over Q, so no extra solutions are introduced by using R.
    assert R.shape == (14, 32) and np.array_equal(R[:, piv], np.eye(14, dtype=np.int64))
    assert np.array_equal(mat, mat[:, piv] @ R)
    assert len(echelon(mat[:, piv])[1]) == 14
    free = sorted(set(range(32)) - set(piv))
    # Put short equations first to bound the partial sums early.
    order = []
    while len(order) < len(free):
        rem = set(free) - set(order)
        choices = [sorted(rem.intersection(np.flatnonzero(row))) for row in R]
        smallest = min((c for c in choices if c), key=len)
        order.extend(sorted(smallest, key=lambda t: -abs(R[:, t]).sum()))
    return np.array(piv), np.array(order), R[:, order]


def ternary():
    piv, free, H = equations()
    suffix = np.cumsum(abs(H)[:, ::-1], axis=1)[:, ::-1] - abs(H)
    # Partial words are stored as base-three integers. Keep only those whose
    # first nonzero trit is positive, plus the all-zero prefix.
    assert max(abs(H).sum(axis=1)) < 64
    H = H.astype(np.int16)
    target = (1 + suffix).astype(np.int16)
    states = np.zeros((1, len(piv)), np.int16)
    code = np.zeros(1, np.int64)
    for j, h in enumerate(H.T):
        parts = []
        ids = []
        for z in (-1, 0, 1):
            update = states + h * z
            keep = np.all(abs(update) <= target[:, j], axis=1)
            if z < 0:
                keep &= code != 0
            parts.append(update[keep])
            ids.append(3 * code[keep] + z)
        states = np.vstack(parts)
        code = np.concatenate(ids)
    # Balanced ternary with digits -1,0,1.
    V = np.zeros((len(code), 32), np.int8)
    V[:, piv] = -states
    for i in free[::-1]:
        z = (code + 1) % 3 - 1
        V[:, i] = z
        code = (code - z) // 3
    assert not np.any(code)
    assert np.all(V[:, free].astype(np.int16) @ H.T == -V[:, piv])
    return V


def census():
    v = ternary()
    w = Counter(map(int, abs(v).sum(axis=1)))
    assert w[0] == 1 and len(v) == 279086
    counts = {k: (1 if k == 0 else 2) * u * 2 ** (32 - k) for k, u in w.items()}
    total = sum(counts.values())
    assert total == 100750137568
    print("non-translated pairs by nonzero half differences", sorted(counts.items()))
    print("non-translated pairs, all at volume 864", total)
    _, b = basis()
    sizes = Counter(map(int, abs(b).sum(axis=0)))
    assert sizes == {8: 6, 24: 58}
    hist = Counter()
    for j in range(7):
        for k in range(59):
            hist[144 + 8 * j + 24 * k] += comb(6, j) * comb(58, k)
    assert hist.total() == 2**64 and hist[864] == 659475378556600144
    print("translated pairs", hist.total(), "at volume 864", hist[864])
    return counts, hist


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    census()
