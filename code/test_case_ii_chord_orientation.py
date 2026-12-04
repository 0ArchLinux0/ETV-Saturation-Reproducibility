#!/usr/bin/env python3
"""Exact orientation regressions for the Case II chord comparisons."""

from fractions import Fraction as F


def orient(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def line_height(p, r, x):
    return p[1] + (r[1] - p[1]) * (x - p[0]) / (r[0] - p[0])


def main():
    h = F(1, 400)
    b = [(1 + i * h, 3 + i * i * h * h) for i in range(4)]

    # q is between b1,b2 and below their chord. It is above or below the
    # extrapolated following chord b2b3 in the two exact test positions.
    x = b[0][0] + h / 2
    current = line_height(b[0], b[1], x)
    following = line_height(b[1], b[2], x)
    q_above_following = (x, (current + following) / 2)
    q_below_following = (x, following - h * h)

    assert following < q_above_following[1] < current
    assert q_below_following[1] < following < current
    # Between b1 and b2, below the chord gives a cup.
    assert orient(b[0], q_above_following, b[1]) > 0
    assert orient(b[0], q_below_following, b[1]) > 0
    # To the left of b2b3, below gives a cap and above gives a cup.
    assert orient(q_above_following, b[1], b[2]) > 0
    assert orient(q_below_following, b[1], b[2]) < 0

    # q is between b2,b3, above the preceding chord b1b2 and below b2b3.
    x = b[1][0] + h / 2
    previous = line_height(b[0], b[1], x)
    current = line_height(b[1], b[2], x)
    q = (x, (previous + current) / 2)
    assert previous < q[1] < current
    # To the right of b1b2, above gives a cup; between b2,b3, below gives a cup.
    assert orient(b[0], b[1], q) > 0
    assert orient(b[1], q, b[2]) > 0

    print("Case II exact chord-orientation regression: PASS")
    print("left-of-following: above => cup; below => cap")
    print("between-chord: below => cup; right-of-previous: above => cup")


if __name__ == "__main__":
    main()
