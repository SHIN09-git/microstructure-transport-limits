"""Whole-interval transport bounds for tetrahedral triplet pairs."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise

from check_known import check_rate
from edge_trial import rates
from fit_vertex import fit, quantize
from flag_current import assess, links, trial
from flag_potential import potential_on
from four_paths import AXES, high
from local_windows import verify as verify_local
from triple import verify_pair
from vertex_field import energy_on, layout

# Endpoint, field anchor, four upper coefficients (u,v,r,c) as decimals.
PLAN = {
    "T55": (
        F(".001"),
        F("1.017"),
        [
            (15, 15, ".119032", "10.949", "3.7721", ".143543"),
            (20, 25, ".083471", "24.579", "4.4907", ".096439"),
            (60, 60, ".066261", "", "", ""),
        ],
    ),
    "W73": (
        F(".0003"),
        F("1.004"),
        [
            (60, 70, ".060159", "125.865", "6.734", ".062415"),
            (100, 100, ".046408", "223.077", "7.9568", ".044873"),
            (200, 200, ".042253", "", "", ""),
        ],
    ),
}
# K3 > floor, sqrt(rho)*K0 < cap for rho >= 10^6, K3/K0 > growth*sqrt(rho).
TAIL = {
    "T55": (".07575", "5.332", ".0142"),
    "W73": (".04924", "11.655", ".00422"),
    "F1": (".04813", "9.040", ".00532"),
}
# Fixed threshold and admissible error for independently varying contrasts.
CUTS = {"T55": (".071", ".0047"), "W73": (".04575", ".00348")}
# Outward bounds at selected *equal*, known contrasts in units of 1e-6.
POINTS = {
    "T55": {15: (167692, 168777), 100: (43944, 101404), 1000: (5195, 78838)},
    "W73": {
        70: (85846, 90094),
        100: (68716, 80411),
        1000: (10739, 53269),
        10000: (1153, 49657),
    },
}


def check(name):
    rows = verify_pair(55) if name == "T55" else verify_local(name)
    a, b = map(high, rows)

    @cache
    def flux(d):
        links3 = list(links(b, d > 0))
        scale = 1 << 35
        current = trial(b, links3, 0, 1 / d if d else 0, scale)
        j = assess(b, links3, current, 0, scale)
        assert j.work2 > 0
        return j

    fixed = flux(0)
    floor, cap, growth = map(F, TAIL[name])
    assert fixed.core == 0 and fixed.work2 > floor * fixed.regular
    bound = potential_on(a, 0)
    assert bound.normalized_upper(F(1, 1000), F("1.001")) < cap
    assert floor > growth * cap
    print(
        name,
        "K3 above",
        float(floor),
        "K0 times d below",
        float(cap),
        "for d >= 1000",
        flush=True,
    )
    if name not in PLAN:
        return
    mesh = layout(a, 12)

    @cache
    def field(d):
        eps = F(1, d)
        w = AXES[0]
        state = fit(mesh, eps, [w])[:, 0]
        return energy_on(a, 12, eps, w, *quantize(mesh, eps, w, state))

    gap, mu, segments = PLAN[name]
    check_rate(0, segments[0][0], mu)
    for row, next_row in pairwise(segments):
        first, d, *coeff = row
        last = next_row[0]
        assert first < last
        u, v, r, c = map(F, coeff)
        assert min(u, v, r, c) > 0
        E = field(d)
        assert E.solid <= u and E.matrix <= v
        J = flux(d)
        assert J.regular <= r * J.work2 and mu * J.core <= c * J.work2
        for z in (first, last):
            assert z / (r + c * z) - (u + gap) * z - v / z > 0
        print(name, "d from", first, "to", last, "gap above", float(gap), flush=True)
    first, d, limit, *_ = segments[-1]
    assert first == d and field(d).at(F(1, d)) < F(limit) < floor - gap
    cut, error = map(F, CUTS[name])
    assert F(limit) + error < cut < floor - error
    for d, (top, bottom) in POINTS[name].items():
        e = F(1, d)
        u = field(d).at(e)
        l = e * flux(d).normalized_lower(e, rates(e).dual)
        assert u < F(top, 10**6) < F(bottom, 10**6) < l
        print(
            name,
            "rho",
            d * d,
            "K0 below",
            float(u),
            "K3 above",
            float(l),
            "ratio",
            float(l / u),
            flush=True,
        )


def verify():
    check_rate(1, 1000, F("1.001"))
    a, b = POINTS["W73"][1000]
    assert b > F("4.96") * a and b - a == 42530
    for name in TAIL:
        check(name)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
