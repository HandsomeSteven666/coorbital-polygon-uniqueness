"""Audit a first-axis tree against the exact ordered gap polytope.

Run one size per process. Only tighten() is imported from the original
checker, so its discarded cells and its rounding/contraction decisions can be
tested against the independent unsimplified domain along the entire path.
The original leaf inequalities are replayed separately with the archived CLI.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
import sys


PROOF_FILES = {
    10: ("coorbital_round3/numerical/ten_first_axis_repaired_tree.jsonl",
         "coorbital_round3/numerical/ten_first_axis_cover_certificate.py",
         "coorbital_round3/numerical/ten_first_axis_certificate_result.json"),
    11: ("coorbital_round3/literature/n11_first_axis_tree.jsonl",
         "coorbital_round3/literature/n11_first_axis_certificate.py",
         "coorbital_round3/literature/n11_first_axis_certificate_result.json"),
    12: ("coorbital_round3/numerical/n12_tn_refinement/first_axis_refined_repaired_tree.jsonl",
         "coorbital_round3/root/n12/first_axis_certificate.py",
         "coorbital_round3/numerical/n12_tn_refinement/first_axis_refined_certificate_result.json"),
}
for size, file_tag in [(14, "250k"), (15, "300k"), (16, "500k")]:
    directory = f"coorbital_round4/numerical/n{size}"
    PROOF_FILES[size] = (f"{directory}/first_axis_{file_tag}_tree.jsonl",
                         f"{directory}/first_axis_certificate.py",
                         f"{directory}/first_axis_certificate_result.json")


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def scaled(value, scale):
    value = Fraction(value)
    number, remainder = divmod(value.numerator * scale, value.denominator)
    assert not remainder, ("inexact input at domain scale", value, scale)
    return number


def exact_extremes(box, largest, reverse):
    """Least and greatest ordered points before intersecting with the fixed sum."""
    lower, upper = box
    least = list(lower)
    least[reverse] = max(least[reverse], least[0])
    least[largest] = max(least)
    greatest = [min(x, upper[largest]) for x in upper]
    greatest[0] = min(greatest[0], greatest[reverse])
    return least, greatest


def empty_witness(least, greatest, low_sum, high_sum, total):
    for i, (lo, hi) in enumerate(zip(least, greatest)):
        if lo > hi:
            return {"reason": "coordinate", "i": i, "lower_num": lo, "upper_num": hi}
    if low_sum > total:
        return {"reason": "minimum_sum", "sum_num": low_sum, "target_num": total}
    if high_sum < total:
        return {"reason": "maximum_sum", "sum_num": high_sum, "target_num": total}
    # The segment between these ordered corners reaches the required sum.
    return None


def verify_enclosure(node, box, least, greatest, low_sum, high_sum, total, below, above):
    """No point on the raw sum slice can lie strictly outside a tightened face.

    To look for x_i < b, cap i and its ordered predecessors at b. If the
    maximum sum exceeds the target, interpolation from the least corner
    produces a strict witness. At equality, only the greatest capped corner
    achieves that sum. The test for x_i > b uses the least floored corner.
    """
    lower, upper = box
    for i, bound in enumerate(lower):
        if least[i] < bound:
            capped_sum = high_sum - sum(max(0, greatest[j] - bound) for j in below[i])
            if greatest[i] < bound or capped_sum > total:
                raise ValueError(f"Node {node}: lower face {i} omits feasible points")
    for i, bound in enumerate(upper):
        if greatest[i] > bound:
            floored_sum = low_sum + sum(max(0, bound - least[j]) for j in above[i])
            if least[i] > bound or floored_sum < total:
                raise ValueError(f"Node {node}: upper face {i} omits feasible points")


def closed_children(box, coordinate, cut):
    lower, upper = box
    assert lower[coordinate] < cut < upper[coordinate], ("non-interior cut", coordinate, cut)
    left_upper, right_lower = list(upper), list(lower)
    left_upper[coordinate] = right_lower[coordinate] = cut
    return (lower, tuple(left_upper)), (tuple(right_lower), upper)


def register(pages, node):
    """Reject repeated IDs even after the corresponding active cell was consumed."""
    assert type(node) is int and node >= 0
    page, index = divmod(node, 65536)
    if page not in pages:
        pages[page] = bytearray(65536)
    assert not pages[page][index], ("repeated child", node)
    pages[page][index] = 1


def run(root, n):
    tree_name, checker_name, frozen_name = PROOF_FILES[n]
    manifest = {x["path"]: x for x in json.loads((root / "FINAL_MANIFEST.json").read_text("utf8"))["files"]}
    bindings = {name: file_hash(root / name) for name in PROOF_FILES[n]}
    assert all(digest == manifest[name]["sha256"] for name, digest in bindings.items())
    source = root / checker_name
    sys.path.insert(0, str(source.parent))
    spec = importlib.util.spec_from_file_location("_first_axis_checker", source)
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    frozen = json.loads((root / frozen_name).read_text("utf8"))
    scale = int(frozen["domain_scale"])  # Every cut and root bound is checked for exact divisibility.
    assert scale > 0
    largest = (n - 1) // 2
    reverse = 2 * largest
    below = [(i,) for i in range(n)]
    below[largest], below[reverse] = tuple(range(n)), (0, reverse)
    above = [(i, largest) for i in range(n)]
    above[0], above[largest] = (0, reverse, largest), (largest,)
    minimum = {15: Fraction(5791, 112500), 16: Fraction(2293, 48000)}.get(n, Fraction(2, 3*n))
    maximum = Fraction(5, 12) if n >= 14 else 2 - (n - 1) * minimum
    lower = [scaled(minimum, scale)] * n
    lower[largest] = scaled(Fraction(2, n), scale)
    initial = tuple(lower), (scaled(maximum, scale),) * n
    active = {0: (initial, initial)}
    pages = {}
    register(pages, 0)
    nodes = splits = feasible_nodes = other_empty = 0
    empty_cells, repaired = [], []
    checked_labels = Counter()
    id_digest = hashlib.sha256()
    total = 2 * scale
    with (root / tree_name).open("rb") as stream:
        header = json.loads(next(stream), parse_float=str)
        assert header["root"] is True and header["dimension"] == n-1 and header["gap_variables"] == n
        assert header["matrix_scale"] == (1 if n % 2 else 2)
        if n >= 14:
            assert Fraction(header["root_gap_upper"]) == maximum
        if n >= 15:
            assert Fraction(header["root_gap_lower"]) == minimum
        for line in stream:
            event = json.loads(line, parse_float=str)
            node, action = event["id"], event["action"]
            assert type(node) is int and node in active, ("disconnected or repeated event", node)
            raw_box, checker_input = active.pop(node)
            nodes += 1
            least, greatest = exact_extremes(raw_box, largest, reverse)
            low_sum, high_sum = sum(least), sum(greatest)
            witness = empty_witness(least, greatest, low_sum, high_sum, total)
            tightened = checker.tighten(checker_input, scale)
            if witness is None:
                feasible_nodes += 1
                if tightened is None or action == "empty":
                    raise ValueError(f"Feasible node {node} discarded by {checker_name} or tree")
                verify_enclosure(node, tightened, least, greatest, low_sum, high_sum, total, below, above)
            if action == "split":
                assert tightened is not None
                coordinate = event["coordinate"]
                assert type(coordinate) is int and 0 <= coordinate < n
                cut = scaled(event["cut"], scale)
                raw_children = closed_children(raw_box, coordinate, cut)
                verified_children = closed_children(tightened, coordinate, cut)
                for child, raw_child, checker_child in zip(
                        (event["left"], event["right"]), raw_children, verified_children):
                    register(pages, child)
                    active[child] = raw_child, checker_child
                splits += 1
            elif tightened is None:
                assert witness is not None
                empty_cells.append({"id": node, "tree_label": action, **witness})
            else:
                label = "TN" if action == "T" else action
                assert label in frozen["leaf_counts"] and action != "empty"
                checked_labels[label] += 1
                id_digest.update(f"{node}:{label}\n".encode("ascii"))
                if witness is not None:
                    other_empty += 1  # A conservative extra check on an infeasible domain.
                if n == 12 and node in (784266, 787686, 788092, 789088, 789106, 789124):
                    assert action == "F" and event["body"] == 0 and witness is None
                    repaired.append(node)
    assert not active and nodes == 2*splits + 1
    assert sum(checked_labels.values()) + len(empty_cells) == splits + 1
    assert nodes == frozen["tree_counts"]["nodes"] and splits == frozen["tree_counts"]["splits"]
    assert len(empty_cells) == frozen["tree_counts"]["empty"]
    assert checked_labels == frozen["leaf_counts"]
    if n == 12:
        assert len(repaired) == 6
    return {"status": "PASS", "satellites": n, "input_sha256": bindings,
            "domain_scale": str(scale), "minimum_gap_over_pi": str(minimum),
            "maximum_gap_over_pi": str(maximum), "largest_gap_index": largest,
            "orientation_pair": [0, reverse], "nodes": nodes, "interior_closed_splits": splits,
            "independently_feasible_nodes": feasible_nodes, "arity_or_id_errors": 0, "frontier": 0,
            "feasible_cells_discarded": 0, "tightened_boxes_omitting_feasible_points": 0,
            "discarded_empty_cells": empty_cells, "infeasible_terminal_cells_kept_for_arithmetic": other_empty,
            "leaf_counts_for_arithmetic": dict(sorted(checked_labels.items())),
            "nonempty_checker_leaf_id_label_stream_sha256": id_digest.hexdigest(),
            "n12_historical_repairs_retained": sorted(repaired)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This audit requires enabled assertions.")
    sys.dont_write_bytecode = True
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Extracted proof archive")
    parser.add_argument("--size", type=int, choices=sorted(PROOF_FILES), required=True)
    parser.add_argument("--output", type=Path, required=True, help="A new output JSON file")
    args = parser.parse_args()
    result = run(args.root.resolve(), args.size)
    with args.output.open("x", encoding="utf8") as out:
        json.dump(result, out, indent=2, ensure_ascii=False)
        out.write("\n")
    print(f"PASS N={args.size}, nodes={result['nodes']}, empty={len(result['discarded_empty_cells'])}")
