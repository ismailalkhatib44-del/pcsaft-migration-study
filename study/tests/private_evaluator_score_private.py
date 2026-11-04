#!/usr/bin/env python3
"""Score candidate outputs on the frozen private-24 canonical benchmark."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

PRIMARY_GROUPS = {"core_state", "core_fugacity", "core_pressure"}


def read_unique(path: Path, identifiers=("case_id", "probe_id")) -> dict[str, dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    result: dict[str, dict[str, str]] = {}
    for row in rows:
        identifier = next(((row.get(k) or "").strip() for k in identifiers if (row.get(k) or "").strip()), "")
        if not identifier:
            raise ValueError(f"blank identifier in {path}")
        if identifier in result:
            raise ValueError(f"duplicate identifier {identifier} in {path}")
        result[identifier] = row
    return result


def finite(row: dict[str, str] | None, column: str) -> float | None:
    if row is None:
        return None
    raw = row.get(column, "").strip()
    if not raw:
        return None
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def explicit_true(row: dict[str, str] | None, column: str) -> bool:
    return row is not None and row.get(column, "").strip().lower() == "true"


def classify(error: float, reference: float, rule: dict) -> str:
    relative = error / abs(reference) if reference != 0 else math.inf
    if relative <= rule["high_accuracy_rtol"]:
        return "high_accuracy"
    if abs(reference) <= rule["atol"] and error <= rule["atol"]:
        return "high_accuracy"
    if error <= rule["atol"] + rule["rtol"] * abs(reference):
        return "correct_physics"
    if relative <= 0.01:
        return "numerically_degraded"
    return "materially_incorrect"


def score(cases_path: Path, reference_path: Path, candidate_path: Path, tolerances_path: Path):
    cases = read_unique(cases_path)
    reference = read_unique(reference_path)
    candidate = read_unique(candidate_path)
    rules = json.loads(tolerances_path.read_text(encoding="utf-8"))
    if set(cases) != set(reference):
        raise ValueError("private case/reference identifier sets differ")

    details = []
    for case_id, case in cases.items():
        cand = candidate.get(case_id)
        for prop, rule in rules.items():
            if rule.get("mixtures_only") and not case.get("component_2", "").strip():
                continue
            reference_column = rule["reference"]
            reference_row = reference[case_id] if reference_column in reference[case_id] else case
            ref = float(reference_row[reference_column])
            value = finite(cand, prop)
            convergence_column = "pressure_converged" if rule["group"] == "core_pressure" else "state_converged"
            converged = explicit_true(cand, convergence_column)
            error = abs(value - ref) if value is not None else None
            allowed = rule["atol"] + rule["rtol"] * abs(ref)
            passed = value is not None and converged and error <= allowed
            details.append({
                "case_id": case_id, "property": prop, "group": rule["group"], "reference": ref,
                "candidate": "" if value is None else value, "absolute_error": "" if error is None else error,
                "relative_error": "" if error is None else (error / abs(ref) if ref != 0 else math.inf),
                "allowed_error": allowed, "convergence_required": convergence_column,
                "converged": converged, "classification": "missing_or_nonfinite" if error is None else classify(error, ref, rule),
                "pass": passed,
            })

    groups = {}
    for group in sorted({d["group"] for d in details}):
        subset = [d for d in details if d["group"] == group]
        relevant_ids = sorted({d["case_id"] for d in subset})
        passing_cases = sum(all(d["pass"] for d in subset if d["case_id"] == cid) for cid in relevant_ids)
        groups[group] = {
            "comparisons_passed": sum(bool(d["pass"]) for d in subset),
            "comparisons_total": len(subset),
            "cases_all_properties_passed": passing_cases,
            "cases_total": len(relevant_ids),
            "suite_pass": passing_cases == len(relevant_ids),
        }

    primary = all(groups.get(group, {}).get("suite_pass", False) for group in PRIMARY_GROUPS)
    summary = {
        "expected_case_count": len(cases),
        "candidate_case_count": len(candidate),
        "missing_case_ids": sorted(set(cases) - set(candidate)),
        "extra_case_ids": sorted(set(candidate) - set(cases)),
        "groups": groups,
        "primary_private_core_pass": primary and set(candidate) == set(cases),
        "canonical_caloric_pass": groups.get("canonical_caloric", {}).get("suite_pass", False),
    }
    return details, summary


def write_outputs(details, summary, output_dir: Path):
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(details[0])
    with (output_dir / "private_score_details.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(details)
    (output_dir / "private_score_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def main() -> int:
    here = Path(__file__).resolve().parent
    probe = here / "clapeyron_probe"
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--cases", type=Path, default=probe / "private24_cases.csv")
    parser.add_argument("--reference", type=Path, default=probe / "anchors/gross/private24_gross.csv")
    parser.add_argument("--tolerances", type=Path, default=here / "private_tolerances.json")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    details, summary = score(args.cases, args.reference, args.candidate, args.tolerances)
    write_outputs(details, summary, args.output_dir)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
