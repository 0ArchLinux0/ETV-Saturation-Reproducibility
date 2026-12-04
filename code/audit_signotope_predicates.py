#!/usr/bin/env python3
"""Brute-force canonical-mask audit for the two ETV predicates, n <= 6.

The reference enumerates every +/- assignment to lexicographically indexed
increasing triples and filters it by the four-point signotope axiom. It does
not reuse either bundled recursive C++ enumerator.

Bit i is 1 for positive orientation and 0 for negative orientation, where i
indexes combinations(range(n), 3) in Python's lexicographic order.
"""

from collections import Counter
from functools import cmp_to_key
from itertools import combinations
import json
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "signotope_state_diff.json"
REPORT = ROOT / "results" / "computational_discrepancy_audit.md"
TARGETS = {
    "545": {"cup": 5, "polygon": 5},  # (5,4,5): no 4-cap, 5-cup, or convex 5-gon
    "646": {"cup": 6, "polygon": 6},  # (6,4,6): no 4-cap, 6-cup, or convex 6-gon
}
EXPECTED_TOTALS = {3: 2, 4: 8, 5: 62, 6: 908}
EXPECTED_FREE = {
    "545": {3: 2, 4: 7, 5: 35, 6: 170},
    "646": {3: 2, 4: 7, 5: 39, 6: 326},
}


def make_model(n):
    triples = list(combinations(range(n), 3))
    index = {triple: i for i, triple in enumerate(triples)}
    quads = [
        (index[a, b, c], index[a, b, d], index[a, c, d], index[b, c, d])
        for a, b, c, d in combinations(range(n), 4)
    ]
    chains = {}
    polygons = {}
    for size in range(3, n + 1):
        chains[size] = [
            tuple(index[seq[i : i + 3]] for i in range(size - 2))
            for seq in combinations(range(n), size)
        ]
    for size in range(3, n + 1):
        witnesses = []
        for subset in combinations(range(n), size):
            for split in range(1 << (size - 2)):
                cup = [subset[0]] + [
                    subset[i + 1] for i in range(size - 2) if split >> i & 1
                ] + [subset[-1]]
                cap = [subset[0]] + [
                    subset[i + 1] for i in range(size - 2) if not (split >> i & 1)
                ] + [subset[-1]]
                cup_triples = tuple(
                    index[tuple(cup[i : i + 3])] for i in range(len(cup) - 2)
                )
                cap_triples = tuple(
                    index[tuple(cap[i : i + 3])] for i in range(len(cap) - 2)
                )
                witnesses.append((cup_triples, cap_triples))
        polygons[size] = witnesses
    return triples, index, quads, chains, polygons


def orientation(mask, index, a, b, c):
    args = (a, b, c)
    inversions = sum(args[i] > args[j] for i in range(3) for j in range(i + 1, 3))
    triple_index = index[tuple(sorted(args))]
    value = 1 if mask >> triple_index & 1 else -1
    return value * (-1 if inversions & 1 else 1)


def is_signotope(mask, quad_constraints):
    for constraint in quad_constraints:
        bits = [(mask >> i) & 1 for i in constraint]
        if sum(bits[i] != bits[i + 1] for i in range(3)) > 1:
            return False
    return True


def has_chain(mask, length, wanted, chain_witnesses):
    if length < 3:
        return False
    if length not in chain_witnesses:
        return False
    for witness in chain_witnesses[length]:
        if all(((mask >> i) & 1) == (wanted == 1) for i in witness):
            return True
    return False

def has_polygon(mask, size, polygon_witnesses):
    if size < 3 or size not in polygon_witnesses:
        return False
    for cup, cap in polygon_witnesses[size]:
        if all((mask >> i) & 1 for i in cup) and all(not ((mask >> i) & 1) for i in cap):
            return True
    return False


def is_free(mask, n, target, chain_witnesses, polygon_witnesses):
    return (
        not has_chain(mask, 4, -1, chain_witnesses)
        and not has_chain(mask, target["cup"], 1, chain_witnesses)
        and not has_polygon(mask, target["polygon"], polygon_witnesses)
    )


def extension_signs(mask, n, index, p, side, cut):
    """Return sorted-triple signs for one formal infinitesimal direction."""
    qpos = p if side < 0 else p + 1
    ppos = p if p < qpos else p + 1

    def ext_to_old(i):
        return p if i == qpos else (i if i < qpos else i - 1)

    rays = [i for i in range(n) if i != p]

    def compare_rays(i, j):
        d = orientation(mask, index, p, i, j)
        dx_sign = (1 if i > p else -1) * (1 if j > p else -1)
        # det(p,i,j) = dx_i * dx_j * (slope_j - slope_i).
        return -1 if d == dx_sign else 1

    rays.sort(key=cmp_to_key(compare_rays))
    rank = {ray: r for r, ray in enumerate(rays)}
    n_ext = n + 1
    signs = {}

    for a, b, c in combinations(range(n_ext), 3):
        labels = (a, b, c)
        if qpos not in labels:
            signs[labels] = orientation(
                mask, index, ext_to_old(a), ext_to_old(b), ext_to_old(c)
            )
            continue

        other = [u for u in labels if u != qpos]
        if ppos not in other:
            old = tuple(ext_to_old(u) for u in labels)
            signs[labels] = orientation(mask, index, *old)
            continue

        r_ext = other[0] if other[1] == ppos else other[1]
        r_old = ext_to_old(r_ext)
        dx_sign = 1 if r_old > p else -1
        slope_difference_sign = 1 if rank[r_old] >= cut else -1
        # orient(p,q,r) = sign(q_x-p_x) sign(r_x-p_x) sign(slope(p,r)-s).
        base = side * dx_sign * slope_difference_sign
        args = (ppos, qpos, r_ext)
        inversions = sum(args[i] > args[j] for i in range(3) for j in range(i + 1, 3))
        signs[labels] = base * (-1 if inversions & 1 else 1)
    return signs


def extension_is_signotope(signs, n):
    for a, b, c, d in combinations(range(n), 4):
        seq = (signs[a, b, c], signs[a, b, d], signs[a, c, d], signs[b, c, d])
        if sum(seq[i] != seq[i + 1] for i in range(3)) > 1:
            return False
    return True


def extension_is_free(signs, n, target, chain_witnesses, polygon_witnesses):
    def sign(_, a, b, c):
        args = (a, b, c)
        inv = sum(args[i] > args[j] for i in range(3) for j in range(i + 1, 3))
        value = signs[tuple(sorted(args))]
        return value * (-1 if inv & 1 else 1)

    def chain_exists(length, wanted):
        if length < 3 or length > n:
            return False
        for seq in combinations(range(n), length):
            if all(sign(0, *seq[i : i + 3]) == wanted for i in range(length - 2)):
                return True
        return False

    def polygon_exists(size):
        if size < 3 or size > n:
            return False
        for subset in combinations(range(n), size):
            for split in range(1 << (size - 2)):
                cup = [subset[0]] + [
                    subset[i + 1] for i in range(size - 2) if split >> i & 1
                ] + [subset[-1]]
                cap = [subset[0]] + [
                    subset[i + 1] for i in range(size - 2) if not (split >> i & 1)
                ] + [subset[-1]]
                if all(sign(0, *cup[i : i + 3]) == 1 for i in range(len(cup) - 2)) and all(
                    sign(0, *cap[i : i + 3]) == -1 for i in range(len(cap) - 2)
                ):
                    return True
        return False

    return not chain_exists(4, -1) and not chain_exists(target["cup"], 1) and not polygon_exists(target["polygon"])


def local_safe_count(mask, n, target, index, chains, polygons):
    safe = 0
    for p in range(n):
        for side in (-1, 1):
            for cut in range(n):
                signs = extension_signs(mask, n, index, p, side, cut)
                if extension_is_signotope(signs, n + 1) and extension_is_free(
                    signs, n + 1, target, chains, polygons
                ):
                    safe += 1
    return safe


def hex_masks(values, bit_count):
    width = (bit_count + 3) // 4
    return [f"{value:0{width}x}" for value in sorted(values)]


def render_markdown(report):
    lines = [
        "# Computational discrepancy audit",
        "",
        "## Scope",
        "",
        "The two predicates are different: `(5,4,5)`-free excludes a 4-cap, a 5-cup, and a convex 5-gon; `(6,4,6)`-free excludes a 4-cap, a 6-cup, and a convex 6-gon. The bundled C++ enumerators implement `(6,4,6)` at every input size. The counts below come from an independent raw-mask reference that enumerates all triple-sign assignments and filters the four-point signotope axiom.",
        "",
        "Masks use lexicographic `combinations(range(n), 3)` indexing; bit `i` is 1 for positive and 0 for negative orientation. The complete canonical symmetric differences are in `results/signotope_state_diff.json`.",
        "",
        "## Exhaustive counts",
        "",
        "| n | all signotopes | (5,4,5)-free | (6,4,6)-free | 545-only | 646-only |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for n, row in report["sizes"].items():
        diff = row["canonical_mask_symmetric_difference"]
        lines.append(
            f"| {n} | {row['all_signotopes']} | {row['free_545']} | "
            f"{row['free_646']} | {len(diff['545_only'])} | {len(diff['646_only'])} |"
        )
    lines.extend(
        [
            "",
            "The `(5,4,5)`-free state set is a subset of the `(6,4,6)`-free set at every tested size. No mask is 545-only. The difference is therefore caused by the stronger forbidden-size requirements in the 545 predicate, not by a disagreement in the common 4-cap rule.",
            "",
            "### Exact symmetric-difference masks",
            "",
        ]
    )
    for n in ("5", "6"):
        row = report["sizes"][n]
        masks = row["canonical_mask_symmetric_difference"]["646_only"]
        lines.append(f"- n={n}: {len(masks)} masks are 646-only.")
        if n == "5":
            lines.append(f"  Masks: `{', '.join(masks)}`.")
        reason = row["646_only_forbidden_reason"]
        lines.append(
            "  Among these, `(5-cup, convex-5-gon)` classifications are "
            f"false/false={reason['5cup_false_5gon_false']}, "
            f"true/false={reason['5cup_true_5gon_false']}, "
            f"false/true={reason['5cup_false_5gon_true']}, "
            f"true/true={reason['5cup_true_5gon_true']}."
        )
    lines.extend(
        [
            "",
            "## Local infinitesimal extensions",
            "",
            "| n | minimum safe directions among 545-free states | among 646-free states | zero-safe states |",
            "|---:|---:|---:|---:|",
        ]
    )
    for n, row in report["sizes"].items():
        a = row["local_safe_directions"]["545"]
        b = row["local_safe_directions"]["646"]
        lines.append(
            f"| {n} | {a['min_safe_directions']} | {b['min_safe_directions']} | "
            f"{a['zero_safe_states']}/{b['zero_safe_states']} |"
        )
    lines.extend(
        [
            "",
            "A safe direction is a formal infinitesimal one-point extension accepted by the signotope axiom and the respective forbidden-pattern checker. These finite abstract signotope results imply the same absence of zero-safe directions for any actual generic realization represented among the masks; they do not assert that every abstract mask is realizable in the real plane.",
            "",
            "## Provenance limitation",
            "",
            "The earlier 545 counts were not accompanied by an accessible source implementation or saved mask dump, so this audit cannot compare old and new implementations mask-by-mask. It independently reproduces the stated aggregates using a different raw-mask enumeration and identifies the exact predicate mismatch. This resolves the numerical discrepancy at the statement level, not the unavailable old-run provenance.",
            "",
            "## Reproduction",
            "",
            "Run `./code/reproduce.sh` in Ubuntu WSL. The script writes this report and the complete JSON mask diff to `results/`.",
            "",
        ]
    )
    return "\n".join(lines)


def run():
    report = {
        "reference": "exhaustive raw +/- triple masks, independently filtered by all four-point axioms",
        "triple_indexing": "lexicographic combinations(range(n), 3)",
        "bit_convention": "bit i = 1 for positive orientation, 0 for negative orientation",
        "targets": TARGETS,
        "sizes": {},
    }

    for n in range(3, 7):
        triples, index, quads, chains, polygons = make_model(n)
        all_states = [
            mask
            for mask in range(1 << len(triples))
            if is_signotope(mask, quads)
        ]
        assert len(all_states) == EXPECTED_TOTALS[n], (n, len(all_states))

        free_sets = {}
        local_stats = {}
        for key, target in TARGETS.items():
            free = {
                mask
                for mask in all_states
                if is_free(mask, n, target, chains, polygons)
            }
            assert len(free) == EXPECTED_FREE[key][n], (key, n, len(free))
            free_sets[key] = free
            safe_counts = [
                local_safe_count(mask, n, target, index, chains, polygons)
                for mask in sorted(free)
            ]
            histogram = Counter(safe_counts)
            assert safe_counts and min(safe_counts) > 0, (key, n, histogram)
            local_stats[key] = {
                "free_states": len(free),
                "zero_safe_states": sum(value == 0 for value in safe_counts),
                "min_safe_directions": min(safe_counts),
                "max_safe_directions": max(safe_counts),
                "histogram": {str(k): histogram[k] for k in sorted(histogram)},
            }

        smaller = free_sets["545"]
        larger = free_sets["646"]
        assert smaller <= larger
        only_545 = smaller - larger
        only_646 = larger - smaller
        reason = Counter()
        for mask in only_646:
            has_5cup = has_chain(mask, 5, 1, chains)
            has_5gon = has_polygon(mask, 5, polygons)
            reason[(has_5cup, has_5gon)] += 1
        assert not only_545
        assert sum(reason.values()) == len(only_646)

        report["sizes"][str(n)] = {
            "triple_count": len(triples),
            "all_signotopes": len(all_states),
            "free_545": len(smaller),
            "free_646": len(larger),
            "intersection": len(smaller & larger),
            "canonical_mask_symmetric_difference": {
                "545_only": hex_masks(only_545, len(triples)),
                "646_only": hex_masks(only_646, len(triples)),
            },
            "646_only_forbidden_reason": {
                "5cup_false_5gon_false": reason[(False, False)],
                "5cup_true_5gon_false": reason[(True, False)],
                "5cup_false_5gon_true": reason[(False, True)],
                "5cup_true_5gon_true": reason[(True, True)],
            },
            "local_safe_directions": local_stats,
        }
        print(
            f"n={n} signotopes={len(all_states)} "
            f"545_free={len(smaller)} 646_free={len(larger)} "
            f"symdiff=({len(only_545)},{len(only_646)}) "
            f"reasons={dict(reason)} "
            f"min_safe_545={local_stats['545']['min_safe_directions']} "
            f"min_safe_646={local_stats['646']['min_safe_directions']}"
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    REPORT.write_text(render_markdown(report), encoding="utf-8")
    print(f"canonical mask comparison written to {OUT.relative_to(ROOT)}")
    print(f"discrepancy report written to {REPORT.relative_to(ROOT)}")


if __name__ == "__main__":
    run()
