"""Rebuild or check the self-contained atlas against its Python witnesses."""

import json
from argparse import ArgumentParser
from pathlib import Path

from atlas import payload

HERE = Path(__file__).parent


def render(write):
    path = HERE / "explorer.html"
    template = (HERE / "explorer.in.html").read_text("utf8")
    assert template.count("/*VOXELS*/") == 1
    content = template.replace(
        "/*VOXELS*/", json.dumps(payload(), ensure_ascii=False, separators=(",", ":"))
    )
    if write:
        path.write_text(content, encoding="utf8", newline="\n")
    assert content == path.read_text("utf8")
    print("verified self-contained explorer", len(content), "characters")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    render(parser.parse_args().write)
