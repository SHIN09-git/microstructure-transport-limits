"""Verify the upper gap envelope, three design witnesses and the insulating flux."""

from hpcheck import check_lower, repair
from hpower import samples, trial
from replay_peak import TAIL, check
from window_fields import verify


def run():
    check()
    a, _ = samples()
    assert check_lower(a, repair(a, trial(a, 12, True))) > TAIL
    verify("peak", upper=True)
    verify("design")
    print("For the contrast-350 lower bound also run window_fields.py.")


if __name__ == "__main__":
    run()
