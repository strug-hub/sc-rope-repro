"""Build Table S9 from the original single-core benchmark measurements."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
REPLICATES = (1, 2, 3)
SETTINGS = {
    "reference": (100, 400, 5, "Reference"),
    "donors30": (30, 400, 5, "Fewer donors"),
    "cells40": (100, 40, 5, "Fewer cells per donor"),
    "genes20": (100, 400, 20, "More target genes"),
}
METHODS = {
    "JLN_PRIMARY": "sc-RoPE JLN",
    "PGMM": "sc-RoPE PGMM",
    "CORRECTED_HL": "sc-RoPE corrected HL",
    "NEBULA_LN": "NEBULA LN",
    "NEBULA_HL": "NEBULA HL",
    "EDGER_QL": "edgeR pseudobulk",
}


def series(calls, s, method):
    return [calls[s, method, i] for i in REPLICATES]


def complete(rows):
    return all(r["status"] == "complete" for r in rows)


def ratio(calls, s):
    pairs = [j["elapsed_seconds"] / p["elapsed_seconds"]
             for j, p in zip(series(calls, s, "JLN_PRIMARY"), series(calls, s, "PGMM"))
             if j["status"] == p["status"] == "complete"]
    return (median(pairs) if pairs else None), len(pairs)


def measure_row(label, records):
    records = [r for r in records if r["status"] in ("complete", "partial")]
    count = len(records)
    cells = [label if count == 3 else label + f" ($n={count}$)"]
    if not records:
        return cells[0] + r" & --- & --- & --- & ---\\"
    for values, places in (([r["elapsed_seconds"] for r in records], 3 if label == "edgeR pseudobulk" else 2),
                           ([r["return_peak_bytes"] / 2**30 for r in records], 3)):
        cells.extend([f"{median(values):.{places}f}", f"{min(values):.{places}f}--{max(values):.{places}f}"])
    return " & ".join(cells) + r"\\"


def make_table(calls, original=True):
    # Retain typography and the already published column definitions.
    header = (HERE / "code/table-header.tex").read_text()
    if not original:
        header = header.replace("Mac measurements", "measurements")
    lines = [header.rstrip()]
    for s, (n, c, g, title) in SETTINGS.items():
        lines.extend([r"\midrule", r"\multicolumn{5}{@{}l}{\itshape " +
                      f"{title} ({n} donors, {c} cells per donor, {g} target genes)" + r"}\\[1pt]"])
        for method, label in METHODS.items():
            if (s, method) == ("genes20", "EDGER_QL"):
                lines.append(label + r" & \multicolumn{4}{c}{\itshape Same call as in the reference panel}\\")
            else:
                lines.append(measure_row(label, series(calls, s, method)))
    all_ok = sum(r["status"] == "complete" for r in calls.values())
    outcome = (f"All {len(calls)} calls returned all requested tests."
               if all_ok == len(calls) else
               f"Of {len(calls)} calls, {all_ok} returned all tests with valid measurements. "
               "Resource summaries include returned, extractable, measured calls, with $n$ shown when fewer than three qualify. "
               "The call-level data give test counts for every call.")
    lines.extend([r"\bottomrule\end{tabular*}\par\smallskip",
                  r"\begin{minipage}{\linewidth}\raggedright",
                  "Entries are the median and range over three independent simulated panels. "
                  "PGMM used the same saved inputs in a later session on the same Mac. " + outcome,
                  r"\par\smallskip Each call used one thread in a fresh R process on an Apple M3 Max "
                  r"with 48~GiB (macOS 26.6.2, R~4.5.2). Elapsed time covers fitting and testing. "
                  r"Peak resident memory includes the worker's starting memory through return (GiB = $2^{30}$ bytes).",
                  r"\par\smallskip sc-RoPE~0.4.1 used model-based and donor-robust Wald tests for cell and donor "
                  "coefficients with Poisson--gamma mixed model (PGMM), joint large-number (JLN) "
                  "and corrected hierarchical likelihood (HL) fits. Among these, PGMM alone retained fit diagnostics, as in the simulation. "
                  r"NEBULA~1.5.3 used model-based Wald tests. edgeR~4.6.1 timing includes donor aggregation, "
                  "filtering, TMM normalization, dispersion estimation and donor quasi-likelihood testing on "
                  "96 genes. The reference and 20-target-gene settings shared the same three edgeR calls."])
    ratios = []
    for s in SETTINGS:
        value, n = ratio(calls, s)
        label = "---" if value is None else f"{value:.2f}"
        ratios.append(label if n == 3 else label + f" ($n={n}$)")
    values = ", ".join(ratios[:-1]) + f" and {ratios[-1]}"
    lines.append(r"\par\smallskip In table order, median within-panel JLN/PGMM elapsed-time ratios "
                 "for pairs with all tests were " + values + ". A ratio above 1 indicates a shorter PGMM runtime.")
    lines.append(r"\end{minipage}\endgroup\end{table}")
    table = "\n".join(lines) + "\n"
    if not original:
        platforms = {r.get("rss_backend") for r in calls.values()}
        system = {"POSIX_GETRUSAGE_SELF_MACOS_BYTES": "macOS",
                  "LINUX_PROC_STATUS_VMHWM_KIB": "Linux"}
        if len(platforms) != 1 or next(iter(platforms)) not in system:
            raise ValueError("Expected one supported memory measurement backend across all 69 calls")
        platform_name = system[platforms.pop()]
        table = table.replace("PGMM used the same saved inputs in a later session on the same Mac.",
                              "All methods use the matched inputs for each panel.")
        table = table.replace("on an Apple M3 Max with 48~GiB (macOS 26.6.2, R~4.5.2)",
                              f"on {platform_name} in this measurement run")
    return table


def write_csv(calls, path):
    fields = ["replicate", "workload", "donors", "cells_per_donor", "total_cells", "pipeline",
              "target_genes", "input_genes", "elapsed_seconds", "peak_rss_bytes", "peak_rss_gib",
              "requested_tests", "available_tests", "status", "warning_count", "paired_jln_over_pgmm_time"]
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for i in REPLICATES:
            for s in SETTINGS:
                for m, label in METHODS.items():
                    r = calls.get((s, m, i))
                    if r is None:
                        continue
                    peak = r.get("return_peak_bytes")
                    time_ratio = (calls[s, "JLN_PRIMARY", i]["elapsed_seconds"] / r["elapsed_seconds"]
                                  if m == "PGMM" and r["status"] == "complete" else None)
                    writer.writerow(dict(replicate=i, workload=s, donors=r["donors"], cells_per_donor=r["cells_per_donor"],
                                         total_cells=r["cells"], pipeline=label, target_genes=r["target_genes"],
                                         input_genes=r["input_genes"], elapsed_seconds=r.get("elapsed_seconds"),
                                         peak_rss_bytes=peak, peak_rss_gib=peak / 2**30 if peak else None,
                                         requested_tests=r["expected_tests"], available_tests=r["available_tests"],
                                         status=r["status"], warning_count=len(r.get("warnings") or []),
                                         paired_jln_over_pgmm_time=time_ratio))



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New output directory")
    parser.add_argument("--measurements", type=Path, help="Directory of 69 newly measured benchmark calls")
    args = parser.parse_args()
    if args.measurements:
        records = [json.loads(path.read_text()) for path in sorted(args.measurements.glob("*.json"))]
    else:
        records = json.loads((HERE / "reference/calls.json").read_text())
    calls = {(r["workload"], r["method"], r["replicate"]): r for r in records}
    planned = {(s, m, i) for s in SETTINGS for m in METHODS for i in REPLICATES
               if (s, m) != ("genes20", "EDGER_QL")}
    if set(calls) != planned or len(records) != 69:
        raise ValueError("Incomplete or duplicate benchmark measurements")
    for r in records:
        if (r["status"] != "complete" or r["expected_tests"] != r["available_tests"]
                or r["elapsed_seconds"] <= 0 or r["return_peak_bytes"] < r["entry_peak_bytes"]):
            raise ValueError(f"Invalid benchmark measurement for {r['method']}")
    args.output.mkdir(parents=True, exist_ok=False)
    table = args.output / "table-s9-benchmark.tex"
    table.write_text(make_table(calls, original=args.measurements is None))
    measurements = args.output / "benchmark-call-measurements.csv"
    write_csv(calls, measurements)
    if args.measurements:
        print("Wrote the remeasured Table S9 and its 69-row CSV.")
        raise SystemExit(0)
    for f in [table, measurements]:
        if f.read_bytes() != (HERE / "reference" / f.name).read_bytes():
            raise SystemExit(f"Difference from the archived file: {f.name}")
    print("Table S9 and its 69-row CSV match the reference byte for byte.")
