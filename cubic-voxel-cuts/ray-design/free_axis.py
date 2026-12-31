"""Bounds for every measuring direction, even if different for each specimen.

The paired 258-voxel examples are identified by their common number of
high-phase face components. Only 41 and 44 also match closed high-cell counts.
"""

from fractions import Fraction as F

from cubical import homology
from edge_limit import solve
from finite_pairs import N, build, instance, profiles
from fit_vertex import fit, quantize
from flag_current import assess, links, trial
from four_paths import AXES
from tilted import add, combine
from vertex_field import energy_on, layout, magnitude

PATTERNS = {
    43: ((52, 225, 295, 420), (135, 153, 224, 227, 246, 315, 385, 426, 431)),
    44: (
        (74, 202, 225, 240, 292, 474),
        (135, 164, 213, 227, 246, 315, 325, 341, 382, 384, 437),
    ),
}
UNIT = 10**6


def samples(count):
    if count == 41:
        return instance(258)
    plus, minus = PATTERNS[count]
    a, b = build(3, [int(i in plus) - int(i in minus) for i in range(500)])
    return (b, a) if count == 44 else (a, b)


def checked(count):
    a, b = samples(count)
    assert len(a) == len(b) == 258
    info = profiles((a, b))
    assert [z[:2] for z in info] == [(3, count), (0, count)]
    for periodic in (False, True):
        left = homology(a, N, periodic)
        right = homology(b, N, periodic)
        assert (left == right) == (count in (41, 44))
    return a, b


def gram(diagonal, value_sum):
    """Polarization using the actual sums of rounded fields."""
    out = [[F(0)] * 3 for _ in AXES]
    for i, v in enumerate(diagonal):
        out[i][i] = v
        for j in range(i):
            out[i][j] = out[j][i] = (value_sum(i, j) - v - diagonal[j]) / 2
    return out


def lower_matrix(mask):
    scale = 1 << 35
    arcs = list(links(mask, False, N))
    currents = [trial(mask, arcs, i, 0, scale) for i in range(3)]

    def cost(current):
        q = assess(mask, arcs, current, 0, scale, N)
        assert not q.core
        return q.regular

    r = gram(
        [cost(v) for v in currents], lambda i, j: cost(add(currents[i], currents[j]))
    )
    mean = [
        [
            F(sum(k * l.delta[i] for k, l in zip(row, arcs, strict=True)), N**3 * scale)
            for i in range(3)
        ]
        for row in currents
    ]
    t = solve([a + b for a, b in zip(r, mean, strict=True)], 3)
    return [
        [sum(mean[k][i] * t[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def upper_matrix(mask, d):
    eps = F(1, d)
    mesh = layout(mask, N)
    v = fit(mesh, eps, AXES)
    fields = [quantize(mesh, eps, p, x) for p, x in zip(AXES, v.T, strict=True)]

    def cost(u, field):
        return magnitude(u) * energy_on(mask, N, eps, u, *field).at(eps)

    return gram(
        [cost(u, field) for u, field in zip(AXES, fields, strict=True)],
        lambda i, j: cost(add(AXES[i], AXES[j]), combine(fields[i], fields[j])),
    )


def positive_difference(matrix, threshold, sign):
    """Exact positive pivots of sign*(matrix - threshold I)."""
    assert sign in (-1, 1)
    assert all(matrix[i][j] == matrix[j][i] for i in range(3) for j in range(3))
    shifted = [
        [sign * (v - (i == j) * threshold) for j, v in enumerate(row)]
        for i, row in enumerate(matrix)
    ]
    solve(shifted, 0)


# Each case gives a lower bound for the three-winding member, and
# (square root of the minimum contrast, upper bound for the zero-winding one).
CASES = {
    41: (4835, [(500, 4107), (1000, 2311)]),
    44: (5813, [(225, 5765), (250, 5314), (1000, 1688)]),
    43: (6269, [(140, 6109), (150, 5760), (200, 4494), (1000, 1058)]),
}


def verify():
    for count, (lower, settings) in CASES.items():
        a, b = checked(count)
        positive_difference(lower_matrix(a), F(lower, UNIT), 1)
        for d, upper in settings:
            positive_difference(upper_matrix(b, d), F(upper, UNIT), -1)
            assert upper < lower
            print(
                "face count",
                count,
                "rho >=",
                d * d,
                "rank 0 below",
                upper,
                "rank 3 above",
                lower,
                "threshold",
                F(lower + upper, 2),
                "absolute tolerance",
                F(lower - upper, 2),
                "in 1e-6",
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
