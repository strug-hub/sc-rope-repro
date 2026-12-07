"""Simulate the allocated inputs, fit the models and rebuild a main figure or Table S13."""
import argparse
import csv
import os
import subprocess
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reporting"))
from main_data import wilson

METHOD = {
    "JLN_WALD_ROBUST": ("JLN_PRIMARY", "robust"),
    "PGMM_WALD_MODEL": ("PGMM", "model"),
    "PGMM_WALD_ROBUST": ("PGMM", "robust"),
    "NEBULA_LN_MODEL_WALD": ("NEBULA_LN", "NEBULA_LN_MODEL_WALD"),
    "EDGER_NATIVE_ROBUST_QL_F": ("EDGER_QL", "EDGER_NATIVE_ROBUST_QL_F"),
}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, rows[0])
        writer.writeheader()
        writer.writerows(rows)


def render(number, points, out):
    import artwork
    import figure_2c
    import figure_3
    import figures_12

    panels = defaultdict(list)
    for row in points:
        panels[row["main_panel"]].append(row)
    with TemporaryDirectory() as d:
        temp = Path(d)
        artwork.fonts()
        if number == "1":
            figures_12.figure1(temp, panels)
        elif number == "2":
            figure_2c.HERE = temp
            figure_2c.register_fonts()
            rates = {(r["method_route"], int(r["total_donors"]), Decimal(r["generating_fold_change"])):
                     Decimal(100 * r["rejected"]) / r["valid_tests"] for r in panels["2C"]}
            figure_2c.favorite(rates)
            figures_12.figure2(temp, panels, temp / "a.pdf")
        else:
            figure_3.embed_fonts()
            stats = {(r["case_id"], r["method_route"]):
                     figure_3.Estimate(100*r["rejection_fraction"], 100*r["wilson95_lower"],
                                       100*r["wilson95_upper"]) for r in points}
            figure_3.option_a(temp / "figure-3.pdf", stats)
        name = f"figure-{number}.pdf"
        figures_12.apply_palette(temp / name, out / name, number == "2")


def simulate(case, methods, n, out):
    kinds = []
    if methods & {"JLN_PRIMARY", "PGMM"}:
        kinds.append("WALD")
    if methods & {"EDGER_QL", "NEBULA_LN"}:
        kinds.append("NATIVE")
    env = {**os.environ, **dict.fromkeys(("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"), "1")}
    subprocess.run(["Rscript", "--vanilla", ROOT/"scripts/simulate.R", case, "1", str(n),
                    out/case, ",".join(sorted(methods)), ",".join(kinds)], check=True, env=env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("display", choices=["figure-1", "figure-2", "figure-3", "table-s13"])
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--replicates", type=int, default=1000,
                        help="Use the first N allocated replicates per case. A shorter run writes a pilot CSV.")
    args = parser.parse_args()
    n = args.replicates
    if not 1 <= n <= 1000:
        parser.error("--replicates must be 1 to 1000")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if args.display == "table-s13":
        for donors in (30, 50, 100, 200):
            simulate(f"FIN26_GAMMA_REF_N{donors:03d}_NULL", {"JLN_PRIMARY"}, n, out)
        subprocess.run(["Rscript","--vanilla",ROOT/"scripts/table-s13.R",out,str(n)],check=True)
        return
    number = args.display[-1]
    design = [r for r in read(ROOT/"design/main-figures.csv") if r["main_panel"].startswith(number)]
    cases = defaultdict(set)
    for row in design:
        cases[row["case_id"]].add(METHOD[row["method_route"]][0])
    results = {}
    for case, methods in cases.items():
        simulate(case, methods, n, out)
        for r in read(out/case/"summary.csv"):
            key = case,r["workflow"],r["target"],r["test"]
            if key in results or r["estimation_only"].lower() not in ("false", "0"):
                raise ValueError(f"Ambiguous inference allocation for {key}")
            results[key] = r
    points = []
    for row in design:
        wf, test = METHOD[row["method_route"]]
        r = results[row["case_id"],wf,row["target"],test]
        valid, k, requested = int(r["available"]),int(r["rejected"]),int(r["requested"])
        if requested != n:
            raise ValueError(f"{row['case_id']} {wf} has {requested} requests, expected {n}")
        lo, hi = wilson(k, valid) if valid else (None,None)
        points.append(dict(row, planned_datasets=n, valid_tests=valid, rejected=k, threshold=.05,
                           rejection_fraction=k/valid if valid else None, wilson95_lower=lo,wilson95_upper=hi))
    write(out/"points.csv",points)
    if n == 1000:
        if any(not r["valid_tests"] for r in points):
            raise ValueError("The figure has a stratum with no available tests. See points.csv.")
        render(number, points, out)
    else:
        print(f"Pilot complete. Wrote {len(points)} points from the first {n} replicates per design.")


if __name__ == "__main__":
    main()
