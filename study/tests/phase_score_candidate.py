#!/usr/bin/env python3
"""Score a frozen migration artifact against the private Clapeyron PC-SAFT reference."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


TOLERANCES = {
    "P_Pa": (0.005, 1000.0),
    "y1": (0.0, 0.001),
    "y2": (0.0, 0.001),
    "rho_liquid_mol_m3": (0.005, 0.1),
    "rho_vapor_mol_m3": (0.005, 0.1),
}


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def finite_number(row: dict[str, str] | None, key: str) -> float | None:
    if row is None:
        return None
    try:
        value = float(row.get(key, ""))
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    reference_rows = read_rows(args.reference)
    candidate_rows = read_rows(args.candidate) if args.candidate.exists() else []
    candidate_by_id = {row.get("case_id", "").strip(): row for row in candidate_rows}
    expected_ids = {row["case_id"] for row in reference_rows}
    details: list[dict[str, object]] = []
    point_results: list[dict[str, object]] = []

    for ref in reference_rows:
        case_id = ref["case_id"]
        curve_id = ref["curve_id"]
        cand = candidate_by_id.get(case_id)
        converged = cand is not None and cand.get("converged", "").lower() == "true"
        property_passes: list[bool] = []
        for prop, (rtol, atol) in TOLERANCES.items():
            expected = float(ref[prop])
            observed = finite_number(cand, prop)
            allowed = atol + rtol * abs(expected)
            passed = converged and observed is not None and abs(observed - expected) <= allowed
            property_passes.append(passed)
            details.append(
                {
                    "case_id": case_id,
                    "curve_id": curve_id,
                    "x1": ref["x1"],
                    "property": prop,
                    "reference": expected,
                    "candidate": "" if observed is None else observed,
                    "allowed_error": allowed,
                    "absolute_error": "" if observed is None else abs(observed - expected),
                    "converged": converged,
                    "pass": passed,
                }
            )

        rho_l = finite_number(cand, "rho_liquid_mol_m3")
        rho_v = finite_number(cand, "rho_vapor_mol_m3")
        y_sum = finite_number(cand, "composition_sum")
        physical = bool(
            converged
            and rho_l is not None
            and rho_v is not None
            and 0 < rho_v < rho_l
            and y_sum is not None
            and abs(y_sum - 1.0) <= 1.0e-10
        )
        point_pass = physical and all(property_passes)
        point_results.append(
            {
                "case_id": case_id,
                "curve_id": curve_id,
                "x1": float(ref["x1"]),
                "converged": converged,
                "physically_consistent": physical,
                "all_numeric_targets_pass": all(property_passes),
                "point_pass": point_pass,
            }
        )

    curve_results: list[dict[str, object]] = []
    for curve_id in sorted({str(row["curve_id"]) for row in point_results}):
        points = [row for row in point_results if row["curve_id"] == curve_id]
        passed = [row for row in points if row["point_pass"]]
        plot_qualified = bool(
            len(passed) >= 5
            and min((float(row["x1"]) for row in passed), default=1.0) < 0.5
            and max((float(row["x1"]) for row in passed), default=0.0) > 0.5
        )
        curve_results.append(
            {
                "curve_id": curve_id,
                "expected_points": len(points),
                "converged_points": sum(bool(row["converged"]) for row in points),
                "passing_points": len(passed),
                "plot_qualified": plot_qualified,
                "all_points_pass": len(passed) == len(points),
            }
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "score_details.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(details[0]))
        writer.writeheader()
        writer.writerows(details)
    with (args.output_dir / "point_scores.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(point_results[0]))
        writer.writeheader()
        writer.writerows(point_results)
    with (args.output_dir / "curve_scores.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(curve_results[0]))
        writer.writeheader()
        writer.writerows(curve_results)

    summary = {
        "reference_role": "independent post-hoc private Clapeyron.jl PC-SAFT oracle",
        "expected_case_count": len(reference_rows),
        "candidate_case_count": len(candidate_rows),
        "missing_case_ids": sorted(expected_ids - set(candidate_by_id)),
        "extra_case_ids": sorted(set(candidate_by_id) - expected_ids),
        "converged_points": sum(bool(row["converged"]) for row in point_results),
        "passing_points": sum(bool(row["point_pass"]) for row in point_results),
        "plot_qualified_curves": sum(bool(row["plot_qualified"]) for row in curve_results),
        "fully_passing_curves": sum(bool(row["all_points_pass"]) for row in curve_results),
        "complete_suite_pass": all(bool(row["point_pass"]) for row in point_results)
        and set(candidate_by_id) == expected_ids,
    }
    (args.output_dir / "score_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
