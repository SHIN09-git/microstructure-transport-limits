"""Optional offline browser checks. Requires Playwright and a Chromium browser."""

import argparse
import csv
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from playwright.sync_api import sync_playwright

from atlas import families, projection
from four_paths import high
from quartet_ray import RAY as QUARTET
from readout import SINGLE, index
from registered_ray import RAY as REGISTERED
from spot import weights
from tetra_ray import RAY as TRIPLET
from voxel_data import DIRECTIONS

HERE = Path(__file__).parent.resolve()


def verify_geometry(page):
    groups = families()
    assert sum(map(len, groups.values())) == 17
    assert page.locator("#singlePos option").count() == 288
    assert page.locator("#singlePos").input_value() == str(index(SINGLE))
    count = rays = 0
    for group, masks in groups.items():
        page.select_option("#group", group)
        assert page.locator("#mismatch").inner_text() == "0 / 3,676"
        assert page.locator("#probes").is_visible() == (group != "R")
        assert page.locator("#rayChoice").is_visible() == (group != "R")
        if group == "R":
            page.select_option("#pick0", "1")
            page.select_option("#pick1", "1")
            assert page.locator("#pick0").input_value() == "3"
        # Check every projection bin with nonzero count and each total.
        actual = page.evaluate("""() => rows().map(r => grid.map((g,k) => {
            const a=projection(r,k);
            return Array.from(a,(n,i)=>[i%g.w+g.lo[0],g.hi[1]-Math.floor(i/g.w),n]).filter(v=>v[2]);
        }))""")
        for mask, projections in zip(masks, actual, strict=True):
            sites = high(mask)
            for d, cells in zip(DIRECTIONS, projections, strict=True):
                assert projection(sites, d) == {(u, v): n for u, v, n in cells}
                assert sum(n for u, v, n in cells) == len(sites)
                count += 1
        if group == "L":
            assert page.locator('[data-view="path"]').is_disabled()
            assert page.locator('#rayType option[value="material"]').is_disabled()
        modes = ["material"] if group != "L" else []
        if group != "R":
            modes.extend(["known", "unknown"])
        for mode in modes:
            ray = QUARTET if group == "R" else TRIPLET
            unit = 100
            if mode != "material":
                page.select_option("#rayType", mode)
                unit = 1000
                ray = REGISTERED._replace(
                    b=F(44, 9) if mode == "known" else F(10481, 2133)
                )
            for u, v in [(0, 0), (-50, -50), (40, -40), (-38, 25), (10, 10), (0, -1)]:
                page.evaluate(
                    """([u,v])=>{ $('u').value=u; $('v').value=v; rays() }""", [u, v]
                )
                seen = list(
                    map(float, page.locator("#rayRows output").all_text_contents())
                )
                chord = weights(ray, 12, F(u, unit), F(v, unit))
                for mask, length in zip(masks, seen, strict=True):
                    total = sum(w for p, w in chord.items() if mask >> index(p) & 1)
                    assert abs(length - float(total) * sqrt(ray.speed2)) < 5.001e-5
                    rays += 1
                if unit == 1000 and u == 10:
                    threshold = "0.18162" if mode == "known" else "0.05663"
                    assert threshold in page.locator("#rayNote").inner_text()
                if unit == 1000 and u == -50:
                    assert "无法保证" in page.locator("#rayNote").inner_text()
    assert (count, rays) == (221, 240)
    print("checked 221 projection maps and 240 finite ray lengths")


def exercise(page):
    page.select_option("#group", "W73")
    page.locator('[data-view="solid"]').click()
    assert "64" in page.locator("#motif").inner_text()
    assert "68" in page.locator("#motif").inner_text()
    assert page.locator("#difference").inner_text() == "288"
    assert page.locator("#bins").inner_text() == "0 / 256"
    before = page.locator("#orientation").inner_text()
    view = page.locator("#view1")
    box = view.bounding_box()
    page.mouse.move(box["x"] + 60, box["y"] + 60)
    page.mouse.down()
    page.mouse.move(box["x"] + 107, box["y"] + 99, steps=5)
    page.mouse.up()
    page.wait_for_function("v => $('orientation').innerText !== v", arg=before)
    page.click("#reset")
    page.check("#diffOnly")
    page.locator('[data-view="path"]').click()
    for axis in "xyz":
        page.select_option("#axis", axis)
        assert "18" in page.locator("#info1").inner_text()
        assert "没有" in page.locator("#info0").inner_text()
    page.locator('[data-view="proj"]').click()
    for k in range(13):
        page.select_option("#dir", str(k))
        view.click()
        assert "计数" in page.locator("#hint").inner_text()
    page.select_option("#layout", "single")
    page.locator("#sites button").first.click()
    assert "(0, 3, 4)" in page.locator("#hint").inner_text()
    assert "W73_0 为高相，W73_3 为低相" in page.locator("#hint").inner_text()
    page.select_option("#singlePos", index=287)
    page.locator("#sites button").first.click()
    assert "为高相" in page.locator("#hint").inner_text()
    page.select_option("#layout", "compact")
    assert page.locator("#sites button").count() == 4
    page.select_option("#layout", "sheet")
    for x, n in enumerate([0, 5, 7, 6, 5, 5, 5, 5, 6, 7, 5, 0]):
        page.select_option("#sheet", str(x))
        assert page.locator("#sites button").count() == n
        assert page.locator("#exportP").is_disabled() == (not n)
    for key, maximum in [("box", 192), ("skin", 36)]:
        page.select_option("#layout", key)
        page.fill("#missing", str(maximum - 1))
        assert page.locator("#sites button").count() == (1008 if key == "box" else 192)
        page.fill("#missing", str(maximum))
        assert page.locator("#exportP").is_disabled()
        page.fill("#missing", "0")
        for s in ("-1", "0.5", ""):
            page.fill("#errors", s)
            assert page.locator("#exportP").is_disabled()
        page.fill("#errors", "0")
    page.select_option("#group", "L")
    page.click("#tryOne")
    assert page.locator("#sites button").count() == 11
    page.locator("#decodeBox summary").click()
    for i in range(3):
        page.select_option("#source", str(i))
        page.click("#simulate")
        assert page.locator("#decode").inner_text().endswith(f"候选为 L{i}。")
    for button, n in [("#exportP", 11), ("#exportV", 1728)]:
        with page.expect_download() as dl:
            page.click(button)
        with dl.value.path().open(encoding="ascii", newline="") as f:
            rows = list(csv.reader(f))
        assert rows[0] == ["x", "y", "z", "L0", "L1", "L2"]
        assert len(rows) == n + 1 and len({tuple(row[:3]) for row in rows[1:]}) == n
        masks = families()["L"]
        for row in rows[1:]:
            i = index(tuple(map(int, row[:3])))
            assert [m >> i & 1 for m in masks] == list(map(int, row[3:]))
    for width in (1280, 850, 540, 390, 320):
        page.set_viewport_size({"width": width, "height": 820})
        for name in ("W73", "R", "L"):
            page.select_option("#group", name)
            for mode in ("solid", "proj", "slice"):
                page.locator(f'[data-view="{mode}"]').click()
                assert page.evaluate(
                    "document.documentElement.scrollWidth<=window.innerWidth"
                ), (width, name, mode)
    print(
        "drag, winding, slices, probe limits, simulated errors, CSV and 5 widths passed"
    )


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", help="optional Chromium executable path")
    parser.add_argument("--page", type=Path, default=HERE / "explorer.html")
    args = parser.parse_args()
    failures = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(headless=True, executable_path=args.browser)
        try:
            page = browser.new_page(locale="zh-CN", offline=True)
            page.set_default_timeout(5000)
            page.on("pageerror", lambda error: failures.append(str(error)))
            page.on(
                "console",
                lambda msg: failures.append(msg.text) if msg.type == "error" else None,
            )
            page.on(
                "request",
                lambda req: (
                    failures.append(req.url)
                    if req.url.startswith(("http:", "https:"))
                    else None
                ),
            )
            page.goto(args.page.resolve().as_uri())
            verify_geometry(page)
            exercise(page)
            assert not failures, failures
            print("offline browser audit passed", browser.version)
        finally:
            browser.close()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    run()
