"""Check the additional degree-18 trial fields for both nominal contrasts."""

from calibration import check
from window_fields import verify

if __name__ == "__main__":
    check()
    verify("switch_upper", upper=True)
    verify("switch_lower")
    print("Also run peak_fields.py and window_fields.py for the shared tables.")
