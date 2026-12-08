"""Independently reconstruct discarded leaves backwards and solve exact rational LPs."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from sympy import Rational
from sympy.solvers.simplex import linprog

from audit_first_axis_coverage import PROOF_FILES


def reversed_lines(path):
    """Read leaf-to-root even for a tree larger than memory."""
    with path.open("rb") as stream:
        position = stream.seek(0, 2)
        first_fragment = b""
        while position:
            length = min(position, 1 << 20)
            position -= length
            stream.seek(position)
            lines = (stream.read(length) + first_fragment).split(b"\n")
            first_fragment = lines[0]
            for line in reversed(lines[1:]):
                if line.strip():
                    yield line
        if first_fragment.strip():
            yield first_fragment


def recover_paths(tree, n, requested):
    lower = [Fraction(2, 3*n)] * n
    upper = [2 - (n - 1) * lower[0]] * n
    lower[(n-1)//2] = Fraction(2, n)
    boxes = {node: (lower.copy(), upper.copy()) for node in requested}
    ancestors = {node: [node] for node in requested}
    found = {}
    for line in reversed_lines(tree):
        event = json.loads(line, parse_float=str)
        if "id" not in event:
            continue
        node = event["id"]
        if node in requested:
            assert event["action"] != "split" and node not in found
            found[node] = event
        if event["action"] == "split":
            descendants = []
            for side in ("left", "right"):
                ids = ancestors.pop(event[side], ())
                if not ids:
                    continue
                index, cut = event["coordinate"], Fraction(event["cut"])
                for target in ids:
                    lo, hi = boxes[target]
                    if side == "left":
                        hi[index] = min(hi[index], cut)
                    else:
                        lo[index] = max(lo[index], cut)
                descendants.extend(ids)
            if descendants:
                assert node not in ancestors
                ancestors[node] = descendants
    assert set(found) == set(requested)
    assert set(ancestors) == {0} and sorted(ancestors[0]) == sorted(requested)
    return boxes, found


def solve_box(n, box, minimize):
    largest = (n - 1)//2
    reverse = 2*largest
    lower, upper = box
    # Use y_i = x_i - lower_i >= 0, and put every cap explicitly in A y <= b.
    rows, rhs = [], []
    for i in range(n):
        cap = [0] * n
        cap[i] = 1
        rows.append(cap)
        rhs.append(upper[i] - lower[i])
        if i != largest:
            row = [0] * n
            row[i], row[largest] = 1, -1
            rows.append(row)
            rhs.append(lower[largest] - lower[i])
    orientation = [0] * n
    orientation[0], orientation[reverse] = 1, -1
    rows.append(orientation)
    rhs.append(lower[reverse] - lower[0])
    direction = 1 if minimize else -1
    value, increments = linprog([direction]*n, rows, [Rational(x.numerator, x.denominator) for x in rhs])
    point = [lo + Fraction(y) for lo, y in zip(lower, increments)]
    assert all(lo <= x <= hi for lo, hi, x in zip(*box, point))
    assert point[largest] == max(point) and point[0] <= point[reverse]
    assert sum(point) == sum(lower) + direction*value
    return sum(point), point


def check_size(root, records, n):
    coverage = json.loads((records / f"coverage_N{n}.json").read_text("utf8"))
    empty = {x["id"]: x for x in coverage["discarded_empty_cells"]}
    repairs = {784266, 787686, 788092, 789088, 789106, 789124} if n == 12 else set()
    boxes, found = recover_paths(root / PROOF_FILES[n][0], n, set(empty) | repairs)
    results = []
    for node in sorted(boxes):
        low, low_point = solve_box(n, boxes[node], minimize=True)
        record = {"id": node, "tree_label": found[node]["action"], "minimum_sum": str(low)}
        if node in empty:
            previous = empty[node]
            assert previous["tree_label"] == found[node]["action"]
            assert previous["reason"] == "minimum_sum" and low > 2
            assert low == Fraction(previous["sum_num"], int(coverage["domain_scale"]))
            record.update(classification="empty", excess_above_two=str(low-2))
        else:
            assert found[node]["action"] == "F" and found[node]["body"] == 0
            high, high_point = solve_box(n, boxes[node], minimize=False)
            assert low <= 2 <= high
            weight = Fraction(0) if high == low else (2-low)/(high-low)
            witness = [a + weight*(b-a) for a, b in zip(low_point, high_point)]
            assert sum(witness) == 2
            assert all(a <= x <= b for a, b, x in zip(*boxes[node], witness))
            largest = (n-1)//2
            assert max(witness) == witness[largest] and witness[0] <= witness[2*largest]
            record.update(classification="retained_for_force_test", maximum_sum=str(high),
                          feasible_normalized_gaps=[str(x) for x in witness])
        results.append(record)
    return {"satellites": n, "empty_count": len(empty), "repairs": len(repairs), "boxes": results}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--records", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = [check_size(args.root, args.records, n) for n in (10, 11, 12)]
    result = {"status": "PASS", "method": "Reverse path reconstruction and exact rational simplex",
              "normalization": "gap/pi; required sum is 2", "cases": cases}
    with args.output.open("x", encoding="utf8") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
    print([(case["satellites"], case["empty_count"], case["repairs"]) for case in cases])
