"""Export all fixed probe plans with 59 explicit pairs for a stand-alone audit.

Run with a new output directory. Uses the standard library only.
"""

import csv
import shutil
import subprocess
import sys
from argparse import ArgumentParser
from pathlib import Path

import readout as ro
from check_samples import add, index
from triple_size import GROUP, construct, delta, spectral_types, translations


def witnesses(out):
    data, _ = translations(spectral_types())
    masks = []
    with (out / "平移向量.csv").open("w", encoding="ascii", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(
            ["pair", "dx", "dy", "dz", "sites_different"]
            + [f"q{x}{y}{z}" for x in range(3) for y in range(3) for z in range(3)]
        )
        for j, q in enumerate(sorted(data)):
            t = min(data[q])
            d = delta(q)
            a, _ = construct(d, t)
            b = sum((a >> index(add(p, t)) & 1) << i for i, p in enumerate(GROUP))
            assert all((b >> i & 1) - (a >> i & 1) == v for i, v in enumerate(d))
            masks.extend([a, b])
            wr.writerow([j, *t, (b ^ a).bit_count(), *q])
    with (out / "平移样品.csv").open("w", encoding="ascii", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(
            ["x", "y", "z"] + [f"p{i:02}_{name}" for i in range(59) for name in "AB"]
        )
        for j, p in enumerate(GROUP):
            wr.writerow([*p, *(m >> j & 1 for m in masks)])
    print("exported", len(masks), "translation witnesses")


def coordinates(out):
    with (
        (out / "测点方案.csv").open("w", encoding="utf-8-sig", newline="") as f,
        (out / "方案索引.csv").open("w", encoding="utf-8-sig", newline="") as g,
    ):
        w = csv.writer(f)
        v = csv.writer(g)
        w.writerow(["范围", "所需距离d", "方案总格数", "点号", "x", "y", "z"])
        v.writerow(
            [
                "范围",
                "所需距离d",
                "最少格数",
                "无漏读时最多读错格数",
                "无读错时最多漏读格数",
                "测点方案首行编号（含表头）",
                "测点方案末行编号（含表头）",
            ]
        )
        count = 1
        n = 0
        for where, fn, limit in [("全盒", ro.fixed, 192), ("外表层", ro.surface, 36)]:
            for d in range(1, limit + 1):
                sites = fn(0, d - 1)
                lower = (
                    max(
                        (a * d + 7) // 8 - b
                        for a, b in [
                            (28, 0),
                            (34, 60),
                            (38, 108),
                            (52, 348),
                            (68, 672),
                            (96, 1296),
                        ]
                    )
                    if limit == 192
                    else max(5 * d, 12 * d - 240)
                )
                assert len(sites) == len(set(sites)) == lower
                v.writerow(
                    [where, d, lower, (d - 1) // 2, d - 1, count + 1, count + lower]
                )
                for j, p in enumerate(sites, 1):
                    assert 0 <= ro.index(p) < 1728
                    if limit == 36:
                        assert 0 in p or 11 in p
                    w.writerow([where, d, lower, j, *p])
                count += lower
                n += 1
    assert n == 228
    print("plans", n, "data rows", count - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    dest = args.directory.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    here = Path(__file__).resolve().parent
    for name in ("verify_plans.py", "probe-sites.csv"):
        shutil.copyfile(here / name, dest / name)
    coordinates(dest)
    witnesses(dest)
    subprocess.run(
        [sys.executable, "-B", "-S", "verify_plans.py", "--write"], cwd=dest, check=True
    )
