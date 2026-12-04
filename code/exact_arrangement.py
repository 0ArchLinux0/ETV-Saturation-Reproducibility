from fractions import Fraction as F
from itertools import combinations
from math import gcd
import hashlib
import json

S = [
    (0, -479), (98, 546), (126, -221), (131, -272),
    (225, -1020), (230, 0), (250, -75), (307, 0), (363, 292),
]
Q = (-1000, 2000)
N, A, B = 6, 4, 6


def orient(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def validate_generic(points):
    pts = sorted((F(x), F(y)) for x, y in points)
    if len({x for x, _ in pts}) != len(pts):
        raise ValueError("repeated x-coordinate")
    for t in combinations(pts, 3):
        if orient(*t) == 0:
            raise ValueError(("collinear triple", t))
    return pts


def has_chain(points, length, turn):
    pts = sorted(points)
    if length > len(pts):
        return False
    for chain in combinations(pts, length):
        if all(turn * orient(*chain[i:i+3]) > 0 for i in range(length - 2)):
            return True
    return False


def has_ngon(points, n):
    pts = sorted(points)
    if n > len(pts):
        return False
    for polygon in combinations(pts, n):
        left, right = polygon[0], polygon[-1]
        inside = polygon[1:-1]
        for mask in range(1 << len(inside)):
            lower = tuple(p for i, p in enumerate(inside) if (mask >> i) & 1)
            upper = tuple(p for i, p in enumerate(inside) if not ((mask >> i) & 1))
            cup = (left, *lower, right)
            cap = (left, *upper, right)
            if all(orient(*cup[i:i+3]) > 0 for i in range(len(cup) - 2)) and \
               all(orient(*cap[i:i+3]) < 0 for i in range(len(cap) - 2)):
                return True
    return False


def flags(points):
    pts = validate_generic(points)
    return {
        "4cap": has_chain(pts, A, -1),
        "6cup": has_chain(pts, B, 1),
        "6gon": has_ngon(pts, N),
    }


def canonical_line(a, b, c):
    g = gcd(gcd(abs(a), abs(b)), abs(c)) or 1
    a, b, c = a // g, b // g, c // g
    if a < 0 or (a == 0 and b < 0):
        a, b, c = -a, -b, -c
    return a, b, c


def arrangement_lines(points):
    pts = sorted((int(x), int(y)) for x, y in points)
    lines = []
    for (x1, y1), (x2, y2) in combinations(pts, 2):
        lines.append(canonical_line(y1-y2, x2-x1, x1*y2-x2*y1))
    lines.extend(canonical_line(1, 0, -x) for x, _ in pts)
    if len(set(lines)) != len(lines):
        raise ValueError("duplicate arrangement lines")
    return lines


def arrangement_vertices(lines, points):
    vertices = {}
    for i, (a, b, c) in enumerate(lines):
        for j in range(i + 1, len(lines)):
            d, e, f = lines[j]
            det = a*e - d*b
            if det == 0:
                continue
            x = F(b*f - e*c, det)
            y = F(d*c - a*f, det)
            vertices.setdefault((x, y), set()).update((i, j))
    regions = 1 + len(lines) + sum(len(ids) - 1 for ids in vertices.values())
    return vertices, regions


def arrangement_cells(lines, points):
    """Exact vertical sweep; sign vectors identify full-dimensional cells."""
    nonvertical = [(F(a), F(b), F(c)) for a, b, c in lines if b != 0]
    critical_x = {F(x) for x, _ in points}
    for i, (a, b, c) in enumerate(nonvertical):
        for d, e, f in nonvertical[i+1:]:
            det = a*e - d*b
            if det:
                critical_x.add(F(b*f - e*c, det))
    xs = sorted(critical_x)
    if not xs:
        raise ValueError("no critical x coordinates")
    strips = [xs[0] - 1]
    strips.extend((u + v) / 2 for u, v in zip(xs, xs[1:]))
    strips.append(xs[-1] + 1)
    cells = {}
    for x in strips:
        ys = sorted({-(a*x + c)/b for a, b, c in nonvertical})
        samples = [ys[0] - 1] if ys else [F(0)]
        samples.extend((u + v) / 2 for u, v in zip(ys, ys[1:]))
        if ys:
            samples.append(ys[-1] + 1)
        for y in samples:
            q = (x, y)
            signs = tuple(1 if a*x + b*y + c > 0 else -1 for a, b, c in lines)
            if any(a*x + b*y + c == 0 for a, b, c in lines):
                raise AssertionError("representative lies on an arrangement line")
            cells.setdefault(signs, q)
    return cells


def sweep_report(points):
    lines = arrangement_lines(points)
    vertices, formula_regions = arrangement_vertices(lines, points)
    cells = arrangement_cells(lines, points)
    if len(cells) != formula_regions:
        raise AssertionError(("arrangement region count", len(cells), formula_regions))
    flags_count = {"4cap": 0, "6cup": 0, "6gon": 0, "safe": 0,
                   "priority_4cap": 0, "priority_6gon": 0}
    safe_reps = []
    for q in cells.values():
        f = flags(list(points) + [q])
        for key in ("4cap", "6cup", "6gon"):
            flags_count[key] += int(f[key])
        if f["4cap"]:
            flags_count["priority_4cap"] += 1
        elif f["6gon"] or f["6cup"]:
            flags_count["priority_6gon"] += 1
        else:
            flags_count["safe"] += 1
            safe_reps.append(q)
    return {
        "lines": len(lines), "vertices": len(vertices),
        "max_concurrency": max(map(len, vertices.values()), default=0),
        "regions_by_vertex_formula": formula_regions,
        "regions_by_vertical_sweep": len(cells),
        "outcomes": flags_count,
        "safe_representatives": [[str(x), str(y)] for x, y in safe_reps],
    }


def local_report(points):
    pts = validate_generic(points)
    records = []
    checked_pair_signs = 0
    for p, point in enumerate(pts):
        x, y = point
        ray_slopes = sorted(F(v-y, u-x) for i, (u, v) in enumerate(pts) if i != p)
        cuts = [ray_slopes[0]-1]
        cuts.extend((u+v)/2 for u, v in zip(ray_slopes, ray_slopes[1:]))
        cuts.append(ray_slopes[-1]+1)
        if len(cuts) != len(pts):
            raise AssertionError("wrong number of slope intervals")
        nearest_x_gap = min(abs(u-x) for i, (u, _) in enumerate(pts) if i != p)
        for side in (-1, 1):
            for cut_index, slope in enumerate(cuts):
                bounds = [nearest_x_gap / 2]
                for i, a in enumerate(pts):
                    if i == p:
                        continue
                    for j in range(i+1, len(pts)):
                        if j == p:
                            continue
                        b = pts[j]
                        base = orient(a, b, point)
                        coeff = (b[0]-a[0])*slope - (b[1]-a[1])
                        if coeff:
                            bounds.append(abs(base / coeff) / 2)
                eps = min(bounds) / 2
                q = (x + side*eps, y + side*eps*slope)
                for i, a in enumerate(pts):
                    if i == p:
                        continue
                    for j in range(i+1, len(pts)):
                        if j == p:
                            continue
                        b = pts[j]
                        if orient(a, b, q) * orient(a, b, point) <= 0:
                            raise AssertionError("finite sample changed a non-p triple sign")
                        checked_pair_signs += 1
                f = flags(list(pts) + [q])
                records.append((p, side, cut_index, str(slope), f))
    digest = hashlib.sha256(repr(records).encode()).hexdigest()
    return {
        "directions": len(records),
        "checked_non_p_pair_signs": checked_pair_signs,
        "safe": sum(not any(r[4].values()) for r in records),
        "blocked_4cap": sum(r[4]["4cap"] for r in records),
        "blocked_6cup": sum(r[4]["6cup"] for r in records),
        "blocked_6gon": sum(r[4]["6gon"] for r in records),
        "directions_sha256": digest,
    }


def determinant_summary(points):
    pts = validate_generic(points)
    determinants = [abs(orient(*triple)) for triple in combinations(pts, 3)]
    return {"triple_count": len(determinants), "min_abs_determinant": str(min(determinants))}


def main():
    base_S = flags(S)
    base_T = flags(S + [Q])
    print(json.dumps({
        "S": {"determinants": determinant_summary(S), "base_flags": base_S, "local": local_report(S), "global": sweep_report(S)},
        "T": {"q": Q, "determinants": determinant_summary(S + [Q]), "base_flags": base_T, "global": sweep_report(S + [Q])},
    }, sort_keys=True))


if __name__ == "__main__":
    main()
