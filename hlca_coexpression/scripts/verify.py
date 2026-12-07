#!/usr/bin/env python3
"""Compare every saved scientific field to the frozen v0.4.1 reference."""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KEYS = ("specification_id", "arm", "request_id")
PROBABILITIES = {"p", "model_p", "p_for_BH", "q_global49", "model_q_common49", "robust_q_common49"}
NUMERIC = PROBABILITIES | {
    "beta", "robust_se", "model_se", "fixed_donor_variance", "fixed_cell_overdispersion",
    "predictor_iqr", "ci_lower", "ci_upper", "model_ci_lower", "model_ci_upper", "beta_per_iqr",
    "se_per_iqr", "ci_lower_per_iqr", "ci_upper_per_iqr", "robust_model_se_ratio",
}


def read_rows(path, full):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    rows = [r for r in rows if full or r["specification_id"] == "R0_reference"]
    indexed = {tuple(r[k] for k in KEYS): r for r in rows}
    if len(indexed) != len(rows):
        raise ValueError(f"Duplicate result keys in {path.name}")
    return indexed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--all", action="store_true")
    args = parser.parse_args()
    reference = read_rows(ROOT / "reference/results/results_long_686.csv", args.all)
    current = read_rows(args.results / "results_long.csv", args.all)
    if reference.keys() != current.keys() or len(reference) != (686 if args.all else 98):
        raise ValueError("Result keys differ from the fixed design")
    max_abs = {}
    comparisons = 0
    for key, source in reference.items():
        observed = current[key]
        if source.keys() != observed.keys():
            raise ValueError("Result column names differ")
        for field, value in source.items():
            other = observed[field]
            if field in NUMERIC and value and other:
                a, b = float(value), float(other)
                max_abs[field] = max(max_abs.get(field, 0.0), abs(a-b))
                # Relative agreement for tiny probabilities prevents small p values
                # from passing merely because both are close to zero.
                atol = 1e-300 if field in PROBABILITIES else 1e-10
                equal = math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=1e-8, abs_tol=atol)
            else:
                equal = value == other
            if not equal:
                raise ValueError(f"{key} {field}: computed {other!r}, expected {value!r}")
            comparisons += 1
    selected = [r for r in current.values() if r["arm"] == "v041_selected" and r["specification_id"] == "R0_reference"]
    summary = {
        "pairs": len(selected), "both_tests_available": sum(r["paired_available"] == "TRUE" for r in selected),
        "native": sum(r["source"] == "native" for r in selected), "recovered": sum(r["source"] == "recovery" for r in selected),
        "robust_BH": sum(float(r["robust_q_common49"]) < .05 for r in selected),
        "model_BH": sum(float(r["model_q_common49"]) < .05 for r in selected),
        "robust_se_larger": sum(float(r["robust_model_se_ratio"]) > 1 for r in selected),
    }
    if tuple(summary.values()) != (49, 49, 38, 11, 18, 21, 31):
        raise ValueError(f"Primary results do not agree with the paper: {summary}")
    result = dict(result="pass", result_rows=len(current), fields_compared=comparisons,
                  primary=summary, max_absolute_differences=max_abs,
                  relative_tolerance=1e-8, absolute_tolerance=1e-10,
                  probability_absolute_tolerance=1e-300)
    (args.results / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Verified {comparisons:,} fields across {len(current)} result rows.")


if __name__ == "__main__":
    main()
