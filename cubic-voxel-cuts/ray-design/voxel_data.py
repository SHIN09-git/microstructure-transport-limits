"""Shared integer data from the parent study. No third-party packages."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check10 import material, observations
from rays import DIRECTIONS, all_lines, small

__all__ = ["DIRECTIONS", "all_lines", "material", "observations", "small"]
