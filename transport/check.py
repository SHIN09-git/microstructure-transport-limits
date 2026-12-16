#!/usr/bin/env python3
"""Lightweight arithmetic and geometry companion, M3 at side 256.

Python >=3.10, standard library only. No downloads, package imports or
solver. By default read and write no files. --svg writes the two-by-two
voxel panel to stdout. All tests are run in both modes.

Does NOT check the low-phase winding cut, connectedness, admissibility of
continuum fields or probe support on every voxel. See REPRODUCE.md for
the complete checkers and the written arguments. Constants and witnesses
refer to SHIN09-git/square-lattice-seven-site-bound @ 3a046fa9.
"""
import argparse
import math
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product

if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE.")

L, h, c = 256, 128, 10**6
N = L**3


def inside(a, b, z):
    return (8*z+a, z, b, a) <= (861, 105, 42, 21)


def site(a, b, z):
    """Sorted circular absolute coordinates, 0 <= a <= b <= z <= h.

    Returns A, B, allowed deletion, allowed addition. A cone parallel
    to one axis is tested for each possible axial coordinate.
    """
    core = z < 26 or (b > 24 and inside(a, b, z))
    axis = (b == 0 and z != 26) or (a == 0 and (
        (b, z) in ((2, 26), (1, 27), (2, 27))))
    cone = any(max(abs(u-64), abs(v-64)) <= min(27, h-t)
               for t, u, v in ((a, b, z), (b, z, a), (z, a, b)))
    rail = a == b == 8
    common = core or axis or (z < h and (cone or rail))
    A, B = common or cone, common or rail
    panel = 2 <= a < 24 < b <= 50 and b < z <= 107
    chip = 125 <= z < h and 64 <= a <= b == 64+h-z
    bump = 125 <= z < h and (a, b) in ((7, 8), (8, 9))
    delete = chip or (panel and (a+b) % 2 == 0 and
                      inside(a, b, z) and not inside(a, b, z+1))
    add = bump or (panel and (a+b) % 2 == 1 and
                   not inside(a, b, z) and inside(a, b, z-1))
    return A, B, delete, add


def at(xyz):
    return site(*sorted(abs((t+h) % L - h) for t in xyz))


def orbit(v):
    return {tuple((x*s) % L for x, s in zip(p, signs))
            for p in permutations(v) for signs in product((-1, 1), repeat=3)}


def geometry():
    # Count each signed-permutation orbit once, including stabilizers.
    volume = va = vb = dm = dp = switches = 0
    diff = set()
    for a, b, z in combinations_with_replacement(range(h+1), 3):
        multiplicity = 1 if a == z else 3 if a == b or b == z else 6
        m = multiplicity << sum(0 < k < h for k in (a, b, z))
        A, B, delete, add = site(a, b, z)
        assert not delete or A and B
        assert not add or not (A or B)
        volume += m
        va += m*A
        vb += m*B
        dm += m*delete
        dp += m*add
        switches += int(add and m == 48)
        if A != B:
            diff.update(orbit((a, b, z)))
    assert volume == N and va == vb == N//2
    assert (dm, dp, switches) == (14088, 12144, 253)
    assert diff == orbit((64, 64, h)) | orbit((8, 8, h))
    assert len(diff) == 24
    for side, port in ((0, 64), (1, 8)):
        seam = {(y, z) for y in range(-h, h) for z in range(-h, h)
                if at((h, y, z))[side]}
        assert seam == {(0, 0)} | set(product((-port, port), repeat=2))
    return diff


def table_distance(diff, offsets):
    # The histogram of unchanged starts cancels. The tuple is chosen so
    # the other starts attain the union bound even after common edits.
    origins = {tuple((i-j) % L for i, j in zip(x, d))
               for x, d in product(diff, offsets)}
    counts = Counter()
    for x in origins:
        words = [at(tuple(i+j for i, j in zip(x, d))) for d in offsets]
        assert all(not (delete or add) for _, _, delete, add in words)
        counts[tuple(v[0] for v in words)] += 1
        counts[tuple(v[1] for v in words)] -= 1
    tv = Q(sum(map(abs, counts.values())), 2*N)
    assert tv == Q(len(origins), N) == Q(len(offsets)*len(diff), N)
    return tv


def log_ceiling(x, u):
    # All omitted exponential terms are positive, so exp(u)>x.
    assert u > 0 and sum(u**i/math.factorial(i) for i in range(25)) > x
    return u


def minimum(a, b, p):
    # Least energy of tF+(1-t)G with Gram data (a,b,p).
    assert a > p and b > p
    t = (b-p)/(a+b-2*p)
    return t*t*a + (1-t)**2*b + 2*t*(1-t)*p


def full_bounds(edited):
    # Analytic formulas: combined-cubic/README.md section 4 and
    # combined-cubic/tolerance.md section 4, specialized to L=256.
    d, D, r = Q(41, 2), Q(201, 2), Q(55, 2)
    U, u = Q(49, 2), Q(17, 2)+edited
    alpha = (D-d)/(U-u)
    log1 = log_ceiling(2*d, Q("3.7136"))
    log2 = log_ceiling(D/d, Q("1.5898"))
    base = L*L/(2*d)+4*(9+Q(16, 3)*(d-Q(1, 2)+log1)-2*(d+1)**2/d)
    correction = (2*u*u/D-2*U*U/d +
                  4*(1+alpha**2/3)/alpha**2*((D+alpha*u)*log2-(D-d)))
    M = 10*D+96*edited
    beta = (base+correction+(c-1)*M/(4*D*D))/L
    p = 1+(c-1)*M/(2*D*L*L)
    if edited:
        H = L*(1+Q(5, 3)+Q(5, 3)*(Q(1, 2)-1/(2*r-1))+
               (L-2*r)/(2*r-1)**2)/4
    else:
        H = L*(1+Q(5, 6)*(2-1/r)+(L-2*r)/(4*r*r))/4
    cost_a = Q(c+1, 2)+edited*Q((c-1)*14088, N)
    cost_b = Q(c+1, 2)+edited*Q((c-1)*12144, N)
    return 1/minimum(H, cost_a, Q(1)), minimum(beta, cost_b, p)/c


def ramp_cost(T, shift):
    # Integrate (V_T(t-shift)-V_1(t))^2 exactly between the breakpoints.
    half = Q(1, 2)
    knots = sorted({-half, half, shift-T*half, shift+T*half})

    def gap(t):
        return min(half, max(-half, (t-shift)/T))-min(half, max(-half, t))
    return sum((b-a)*(gap(a)**2+gap(a)*gap(b)+gap(b)**2)/3
               for a, b in zip(knots, knots[1:]))


def probes(percent):
    # Constants of the admissible patch and support tests are inputs
    # here. The separate registered_probe.py reconstructs those inputs.
    w, T, d, b = {1: (10, 2, 145, 176), 3: (20, 7, 305, 240)}[percent]
    ell = 201
    R = 1+Q(5, 3)+Q(5, 3)*(Q(1, 2)-Q(1, w))+Q(L-w-1, w*w)
    J, j = ramp_cost(ell, 0), ramp_cost(T, Q(1, 2) if T == 2 else 0)
    assert J == Q((ell-1)**2, 12*ell)
    assert j == {2: Q(1, 6), 7: Q(3, 7)}[T]
    P = Q(3710003, 6000000)+Q(5887181, 100000*c)
    la = (4/R+Q(1, 264))/L
    ua = (4*P+Q(1, ell)+8*(1+J)/c+Q(L*L-265, c))/L
    lb = (Q(4, L)+Q(1, 264))/L
    ub = ((1101+Q(37*ell-1101, c))/(ell*ell)+72*(1+J)/c+
          (d-109+b*(1+j)+Q(L*L-d-b, T))/c)/L
    na = L*L+4*sum(min(2*abs(i), w)**2 for i in range(-h, h))+9*(ell-1)+63
    nb = T*L*L+109*(ell-T)+63+4*55
    assert max(na, nb)*100 < N*percent
    assert (na, nb) == {1: (167159, 153046), 3: (455719, 480181)}[percent]
    wa, wb, s = {1: ("3.659", "3.162", "11.33"), 3: ("2.537", "1.976", "26.15")}[percent]
    assert 0 < lb < ub < la < ua and ua/la < Q(wa) and ub/lb < Q(wb)
    assert la/ub > Q(s)
    return f"<{percent}%: A {na:,}, B {nb:,} labels; widths <{wa}, <{wb}; separation >{s}"


def sections():
    """Render exact nominal sections to plain SVG, no image dependencies."""
    print('<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="636" '
          'viewBox="0 0 1120 636" font-family="DejaVu Sans,Arial,sans-serif" '
          'fill="#142d43" role="img" aria-labelledby="title desc">')
    print('<title id="title">Same positions in two 256-cubed periodic cells</title>')
    print('<desc id="desc">Gold is high phase. At the seam, A opens a funnel '
          'and interrupts a wire. B interrupts the funnel and opens the wire. '
          'Only the central voxel differs within each displayed section.</desc>')

    def label(x, y, string, size=19, weight=400, color="#142d43", anchor="start"):
        print(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" '
              f'font-size="{size}" font-weight="{weight}">{string}</text>')

    def rect(x, y, w, h, fill, stroke="none", line=1):
        print(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" '
              f'stroke="{stroke}" stroke-width="{line}"/>')

    hi, lo = "#f4b547", "#143451"
    rect(0, 0, 1120, 636, "#f6f8f9")
    label(36, 42, "Where the five apertures lead", 29, 700)
    for x, color, key in [(703, hi, "High phase"), (884, lo, "Low phase")]:
        rect(x, 22, 21, 21, color)
        label(x+30, 40, key, 19)
    label(36, 75, "Nominal M3  /  256³  /  x increases to the right  /  each outline marks one changed voxel", 19)
    for side, start in enumerate((255, 686)):
        label(start+196, 118, "Cell " + "AB"[side], 25, 700, anchor="middle")
    for row, (port, name, captions) in enumerate([
            (64, "Outer site", ["Open funnel", "Blocked funnel"]),
            (8, "Inner site", ["Interrupted wire", "Continuous wire"])]):
        y0 = 133+225*row
        label(36, y0+69, name, 22, 700)
        label(36, y0+99, f"y = z = {port}", 19)
        for side, x0 in enumerate((255, 686)):
            assert sum(A != B for A, B, _, _ in
                       (at((h+i, port+j, port)) for i, j in
                        product(range(-11, 12), range(-4, 5)))) == 1
            rect(x0, y0, 391, 153, lo)
            for j in range(-4, 5):
                for i in range(-11, 12):
                    bit = at((h+i, port+j, port))[side]
                    if bit:
                        rect(x0+(i+11)*17, y0+(4-j)*17, 17, 17, hi)
            print('<g stroke="#ffffff" stroke-opacity=".18" stroke-width=".7">')
            for i in range(1, 23):
                print(f'<path d="M{x0+i*17},{y0}v153"/>')
            for j in range(1, 9):
                print(f'<path d="M{x0},{y0+j*17}h391"/>')
            print('</g>')
            rect(x0+187, y0+68, 17, 17, "none", "#101f2e", 5)
            rect(x0+187, y0+68, 17, 17, "none", "#ffffff", 2.6)
            label(x0+196, y0+184, captions[side], 20, 700, anchor="middle")
    rect(36, 569, 1048, 1, "#bfd0da")
    label(36, 597, "Each section is 23 × 9 voxels centered at x = 128. The two rows show different positions.", 18)
    label(36, 622, "Each site has four sign choices on each of three axes: 2 × 4 × 3 = 24 changes. The central aperture stays open.", 16)
    print('</svg>')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--svg", action="store_true", help="write the section panel to stdout")
    args = parser.parse_args()
    diff = geometry()
    d6 = table_distance(diff, [(1,4,5),(3,3,0),(4,8,3),(5,1,4),(7,6,7),(8,5,1)])
    d8 = table_distance(diff, [(0,2,5),(1,0,6),(2,7,1),(3,4,7),
                               (5,6,0),(6,8,4),(7,1,8),(8,5,2)])
    assert d6 == Q(9, 1048576) and d8 == Q(3, 262144)
    lines = [f"M3: {len(diff)} of {N:,} labels differ; high fraction 1/2 in each",
             f"Common edits: D6 = {d6}, D8 = {d8} ({float(100*d8):.8f}%)"]
    for mode, tag, floor in [(0, "Nominal", "54.83"), (1, "Allowed edits", "38.48")]:
        low, high = full_bounds(mode)
        assert low > high * Q(floor)
        lines.append(f"{tag}: A >= {low}; B <= {high}; ratio > {floor}")
    assert Q("7.40")**2 < Q("54.83")
    lines += [probes(1), probes(3)]
    if args.svg:
        sys.stdout.reconfigure(encoding="utf-8")
        sections()
    else:
        print(*lines, sep="\n")
        print("PASS: discrete counts and arithmetic only. See transport/REPRODUCE.md.")


if __name__ == "__main__":
    main()
