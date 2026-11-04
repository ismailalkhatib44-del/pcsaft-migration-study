#!/usr/bin/env python3
"""Score normalized candidate PC-SAFT results against the frozen EgiChem suite."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


PROPERTY_COLUMNS = {
    "molar_density_mol_m3": ("molar_density_mol_m3", "rho_mol_m3"),
    "Z": ("Z", "Z_derived"),
    "mass_density_kg_m3": ("mass_density_kg_m3", "rho_mass_kg_m3"),
    "Ares_J_mol": ("Ares_J_mol",),
    "Hres_J_mol": ("Hres_J_mol",),
    "Sres_J_mol_K": ("Sres_J_mol_K", "Sres_EgiChem_J_mol_K"),
}

EXPECTED_COLUMNS = {
    "molar_density_mol_m3": "molar_density_mol_m3",
    "Z": "Z_derived",
    "mass_density_kg_m3": "mass_density_kg_m3",
    "Ares_J_mol": "Ares_J_mol",
    "Hres_J_mol": "Hres_J_mol",
    "Sres_J_mol_K": "Sres_J_mol_K",
}


def read_unique_cases(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    result: dict[str, dict[str, str]] = {}
    for row in rows:
        case_id = (row.get("case_id") or "").strip()
        if not case_id:
            raise ValueError(f"Blank case_id in {path}")
        if case_id in result:
            raise ValueError(f"Duplicate case_id {case_id} in {path}")
        result[case_id] = row
    return result


def find_candidate_value(row: dict[str, str], property_name: str) -> tuple[float | None, str | None]:
    for column in PROPERTY_COLUMNS[property_name]:
        raw = row.get(column)
        if raw is not None and raw.strip() != "":
            try:
                value = float(raw)
            except ValueError:
                return None, column
            return (value if math.isfinite(value) else None), column
    return None, None


def candidate_converged(row: dict[str, str] | None) -> bool:
    if row is None:
        return False
    raw = row.get("state_converged", row.get("converged", ""))
    return raw.strip().lower() == "true"


def score(expected_path: Path, candidate_path: Path, tolerances_path: Path) -> tuple[list[dict], dict]:
    expected = read_unique_cases(expected_path)
    candidate = read_unique_cases(candidate_path)
    tolerances = json.loads(tolerances_path.read_text(encoding="utf-8"))
    details: list[dict] = []

    for case_id, expected_row in expected.items():
        candidate_row = candidate.get(case_id)
        converged = candidate_converged(candidate_row)
        for property_name, tolerance in tolerances.items():
            reference = float(expected_row[EXPECTED_COLUMNS[property_name]])
            value, source_column = (find_candidate_value(candidate_row, property_name)
                                    if candidate_row is not None else (None, None))
            if value is None:
                details.append({
                    "case_id": case_id, "property": property_name, "group": tolerance["group"],
                    "reference": reference, "candidate": "", "absolute_error": "",
                    "relative_error": "", "allowed_error": tolerance["atol"] + tolerance["rtol"] * abs(reference),
                    "classification": "missing_or_nonfinite", "pass": False, "candidate_column": source_column or "",
                    "converged": converged,
                })
                continue
            absolute_error = abs(value - reference)
            relative_error = absolute_error / abs(reference) if reference != 0.0 else math.inf
            allowed_error = tolerance["atol"] + tolerance["rtol"] * abs(reference)
            passed = converged and absolute_error <= allowed_error
            near_zero = abs(reference) <= tolerance["atol"]
            if relative_error <= tolerance["high_accuracy_rtol"] or (near_zero and absolute_error <= tolerance["atol"]):
                classification = "high_accuracy"
            elif passed:
                classification = "correct_physics"
            elif relative_error <= 0.01:
                classification = "numerically_degraded"
            else:
                classification = "materially_incorrect"
            details.append({
                "case_id": case_id, "property": property_name, "group": tolerance["group"],
                "reference": reference, "candidate": value, "absolute_error": absolute_error,
                "relative_error": relative_error, "allowed_error": allowed_error,
                "classification": "not_converged" if not converged else classification, "pass": passed,
                "candidate_column": source_column, "converged": converged,
            })

    groups: dict[str, dict] = {}
    for group in sorted({item["group"] for item in details}):
        subset = [item for item in details if item["group"] == group]
        case_ids = sorted({item["case_id"] for item in subset})
        passing_cases = sum(all(item["pass"] for item in subset if item["case_id"] == cid) for cid in case_ids)
        groups[group] = {
            "comparisons_passed": sum(bool(item["pass"]) for item in subset),
            "comparisons_total": len(subset),
            "cases_all_properties_passed": passing_cases,
            "cases_total": len(case_ids),
        }
    complete_identifier_set = set(candidate) == set(expected)
    summary = {
        "expected_case_count": len(expected),
        "candidate_case_count": len(candidate),
        "missing_case_ids": sorted(set(expected) - set(candidate)),
        "extra_case_ids": sorted(set(candidate) - set(expected)),
        "groups": groups,
        "complete_identifier_set": complete_identifier_set,
        "required_suite_pass": complete_identifier_set and groups.get("required", {}).get("cases_all_properties_passed", 0) == len(expected),
        "challenge_suite_pass": complete_identifier_set and groups.get("challenge", {}).get("cases_all_properties_passed", 0) == len(expected),
    }
    return details, summary


def write_outputs(details: list[dict], summary: dict, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = ["case_id", "property", "group", "reference", "candidate", "absolute_error",
              "relative_error", "allowed_error", "classification", "pass", "candidate_column", "converged"]
    with (output_dir / "public_score_details.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(details)
    (output_dir / "public_score_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def main() -> int:
    here = Path(__file__).resolve().parent
    experiment = here.parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--expected", type=Path, default=experiment / "public_reference/egichem/frozen/expected_results.csv")
    parser.add_argument("--tolerances", type=Path, default=here / "tolerances.json")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    details, summary = score(args.expected, args.candidate, args.tolerances)
    write_outputs(details, summary, args.output_dir)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
