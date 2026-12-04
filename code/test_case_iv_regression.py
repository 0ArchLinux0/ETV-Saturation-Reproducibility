#!/usr/bin/env python3
"""Regression for the omitted V2 Case IV branch and false slope inference."""

from fractions import Fraction as F
from itertools import combinations

Point = tuple[F, F]


def slope(p: Point, q: Point) -> F:
    assert p[0] < q[0]
    return (q[1] - p[1]) / (q[0] - p[0])


def orient(p: Point, q: Point, r: Point) -> F:
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def main() -> None:
    # m=3 is the smallest parameter used by the transfer theorem (n=m+2>=5).
    m = 3
    h = F(1, 100 * m)
    b = [
        (F(1) + (i - 1) * h, F(3) + (i - 1) ** 2 * h**2)
        for i in range(1, m + 1)
    ]
    c: Point = (F(2), F(10))
    q: Point = (F(3, 2), F(7))

    points = [*b, c, q]
    assert len({p[0] for p in points}) == len(points)
    assert all(orient(*triple) != 0 for triple in combinations(points, 3))
    assert b[-1][0] < q[0] < c[0]
    assert orient(b[0], c, q) > 0  # q is above b_1c.
    assert orient(b[-1], c, q) > 0  # q is also above b_mc.

    s1 = slope(b[0], q)
    chord = slope(b[0], c)
    qc = slope(q, c)
    assert (s1, chord, qc) == (F(8), F(7), F(6))
    assert s1 > chord > qc
    assert not s1 < qc  # The V2 inference, from q above b_m c alone, is false.

    chain = [*b, c]
    chain_slopes = [slope(p, r) for p, r in zip(chain, chain[1:])]
    assert all(x < y for x, y in zip(chain_slopes, chain_slopes[1:]))
    assert s1 > qc  # b_1,q,c is a cap, completing the omitted polygon branch.

    print("PASS: exact V2 Case IV regression")
    print(f"slope(b1,q)={s1}; slope(b1,c)={chord}; slope(q,c)={qc}")
    print("q is above both b1c and b_mc; the omitted b1c branch forms a cup+cap polygon.")


if __name__ == "__main__":
    main()
