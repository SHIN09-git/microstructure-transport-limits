"""Standard-library replay of the iso10 geometry and conditional response bounds."""

from fractions import Fraction as F

import calibration
import insulation_threshold
import paired
import replay_assignment
import replay_join
import replay_peak
import replay_window
from check10 import DEN, verify


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    lo, up = verify("iso10", 436, 1, 3045)
    assert F(lo[0][0], DEN) > max(paired.A_FLOOR, replay_assignment.A_ZERO[0])
    assert F(up[0][0], DEN) < paired.B_COEFF
    assert replay_join.B_ZERO >= paired.B_FLOOR
    print(
        "The remaining checks assume the certified phase-energy tables and series enclosures."
    )
    for module in (
        replay_join,
        replay_assignment,
        replay_window,
        replay_peak,
        calibration,
        insulation_threshold,
        paired,
    ):
        print("\n---", module.__name__, "---")
        module.check()
    print(
        "\nPassed geometry and conditional bounds. See iso10-results.md for rebuilding witnesses."
    )


if __name__ == "__main__":
    check()
