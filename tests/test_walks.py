"""Tests the part of scripts/walks.py that turns names of OEIS entries about walks into rules."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from walks import LARGEST, walk_rule  # noqa: E402

PLANE = "Number of walks within N^2 (the first quadrant of Z^2) starting "
SPACE = "Number of walks within N^3 (the first octant of Z^3) starting "


def test_names():
    for name, rule, coordinates, times in (
        (PLANE + "at (0,0) and consisting of n steps taken from {(-1, 0), (1, -1), (1, 1)}.",
         "steps=-1,0 1,-1 1,1;region=x>=0 y>=0", 2, 1),
        # the height never goes down, so only one coordinate matters
        (PLANE + "at (0, 0) and consisting of n steps taken from {(-1, 0), (1, 0), (1, 1)}.",
         "steps=-1,0 1,0 1,1;region=x>=0 y>=0", 1, 1),
        (PLANE + "at (0,0), ending on the vertical axis and consisting of 2 n steps taken from {(-1, 0), (1, 1)}.",
         "steps=-1,0 1,1;region=x>=0 y>=0;end=x=0;length=2n", 1, 2),
        (PLANE + "at (0, 0), ending on the vertical axis and consisting of 2n steps taken from {(-1, -1), (1, 1)}.",
         "steps=-1,-1 1,1;region=x>=0 y>=0;end=x=0;length=2n", 2, 2),
        (PLANE + "and ending at (0,0) and consisting of 2*n steps taken from {(-1, -1), (1, 1)}.",
         "steps=-1,-1 1,1;region=x>=0 y>=0;end=x=0 y=0;length=2n", 2, 2),
        (PLANE + "and ending at (0,0), and consisting of n steps taken from {(-1, 0), (1, 0)} (king moves).",
         "steps=-1,0 1,0;region=x>=0 y>=0;end=x=0 y=0", 2, 1),
        (SPACE + "at (0,0,0) and consisting of n steps taken from {(-1, -1, -1), (-1, 1, 0), (1, 0, 0)}.",
         "steps=-1,-1,-1 -1,1,0 1,0,0;region=x>=0 y>=0 z>=0", 3, 1),
    ):
        assert walk_rule(name) == (rule, LARGEST[coordinates] // times), (name, walk_rule(name))


def test_names_without_a_rule():
    for name in (
        "Number of walks on square lattice.",
        PLANE + "at (1,0) and consisting of n steps taken from {(-1, 0), (1, 0)}.",
        PLANE + "at (0,0), ending on the horizontal axis and consisting of n steps taken from {(-1, 0), (1, 0)}.",
        PLANE + "at (0,0) and consisting of n steps taken from {(-1, 0, 1), (1, 0, 0)}.",  # too many coordinates
        PLANE + "at (0,0,0) and consisting of n steps taken from {(-1, 0), (1, 0)}.",
        PLANE + "at (0,0) and consisting of n steps taken from {(-1, 0), (-1, 0)}.",  # twice the same step
        PLANE + "at (0,0) and consisting of n steps taken from {(-1, 0), 1, 0)}.",
        PLANE + "at (0,0) and consisting of n steps taken from {(-1, 0), (1, 0)}, never the same one twice.",
        "",
    ):
        assert walk_rule(name) is None, name


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
