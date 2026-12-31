"""Regenerate or check the atlas CSV against each construction, without a browser."""

from argparse import ArgumentParser
from pathlib import Path

from atlas import families
from four_paths import POINTS

DEST = Path(__file__).with_name("samples.csv")


def export(write=False):
    data = families()
    columns = {}
    for k in ("W73", "F1", "T55", "T29", "T41", "R", "L"):
        for i, mask in enumerate(data[k]):
            name = k + ("_" + str(3 * i) if len(data[k]) == 2 else str(i))
            columns[name] = mask
    assert len(columns) == 17
    rows = ["x,y,z," + ",".join(columns)]
    for i, p in enumerate(POINTS):
        rows.append(",".join(map(str, (*p, *(v >> i & 1 for v in columns.values())))))
    raw = "\n".join(rows) + "\n"
    if write:
        DEST.write_text(raw, encoding="ascii", newline="\n")
    assert DEST.read_text("ascii") == raw
    print("confirmed 17 samples at all 1728 sites")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    export(parser.parse_args().write)
