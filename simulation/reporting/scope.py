"""Rebuild simulation Figure S4 and Data S5 locally from the verified release tables.

Run python3 build_scope.py. A path to the integration directory may be supplied
as the first command-line argument. Requires pdflatex. No models are fitted.
"""
import csv
import hashlib
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
RESULTS = ROOT / "data/integrated/tables/candidate_scientific_results.csv"
DESIGN = ROOT / "data/design/scope"
SCENARIOS = {
    "BASELINE": "Constant donor and cell variances",
    "DONOR_INDEPENDENT": "Donor variance, independent",
    "DONOR_MAGNITUDE": "Donor variance, increases with $|z|$",
    "DONOR_DIRECTIONAL": "Donor variance, increases with $z$",
    "CELL_INDEPENDENT": "Cell variance, independent",
    "CELL_MAGNITUDE": "Cell variance, increases with $|x|$",
    "CELL_DIRECTIONAL": "Cell variance, increases with $x$",
    "EXTRA_NB_NOISE": "Extra negative-binomial count noise",
}
WALD = ["JLN_WALD_MODEL", "JLN_WALD_ROBUST"]
TARGETS = {"z":"between-donor", "x":"within-donor cell"}
COUNTS = [30, 50, 100, 200]

def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def check_mc(row):
    n = int(row["available"])
    p = int(row["rejected"]) / n
    z = 1.959963984540054
    den = 1 + z * z / n
    center = (p + z * z / (2 * n)) / den
    half = z / den * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    assert abs(p - float(row["rate"])) < 1e-10
    assert abs(math.sqrt(p * (1 - p) / n) - float(row["mcse"])) < 1e-10
    for field, bound in [("lo", center - half), ("hi", center + half)]:
        assert abs(float(row[field]) - bound) < 1e-8

def main():
    designs = {r["case_id"]:r for r in read_rows(DESIGN / "CASE_DESIGN.csv")}
    rows, data = {}, []
    for r in read_rows(RESULTS):
        if r["group"] != "scope" or not r["case"].startswith("EXT26_SCOPE_"):
            continue
        if r["panel"] not in ("SIM-SCOPE-P01", "SIM-SCOPE-P02") or r["method_route"] not in WALD:
            continue
        d = designs[r["case"]]
        assert d["scenario"] == r["scenario"] and r["target"] in TARGETS
        assert (d["C_mean"], d["layout"], d["baseline_mean"], d["cell_variance"],
                d["donor_variance"], d["beta_x"], d["beta_z"]) == (
            "400", "CONSTANT", "0.5", "0.25", "0.35", "0.0", "0.0")
        assert int(r["available"]) == int(r["planned"]) == int(r["observed_rows"]) == 2000
        assert int(r["estimate_n"]) == int(r["ci_n"]) == 2000 and r["workflow"] == "JLN_PRIMARY"
        check_mc(r)
        key = (d["scenario"], r["target"], int(r["N"]), r["method_route"])
        assert key not in rows
        rows[key] = r
        data.append({
            "display": "Figure S4", "case_id": r["case"], "source_panel":r["panel"],
            "scenario": d["scenario"], "varying_level": d["mechanism"],
            "alignment": d["profile_alignment"], "heterogeneous_variance_multiplier": ("log(4)*4^q/3" if d["profile_alignment"] not in ("NONE", "") else "1"), "response_family": d["outcome_family"],
            "negative_binomial_size": d["nb_size"] if d["outcome_family"] != "POISSON" else "",
            "donors": int(r["N"]), "cells_per_donor": 400, "unit_offset": 1,
            "design_conditional_marginal_mean": d["baseline_mean"], "generating_slope": 0,
            "target": r["target"], "contrast": TARGETS[r["target"]], "workflow": r["workflow"],
            "test": r["method_route"], "planned": int(r["planned"]), "valid": int(r["available"]),
            "missing": int(r["planned"])-int(r["available"]), "rejected_at_0.05": int(r["rejected"]),
            "rejection_fraction":r["rate"],"mcse_fraction":r["mcse"],"wilson95_lower":r["lo"],"wilson95_upper":r["hi"],
            "estimate_n":r["estimate_n"], "mean_log_slope":r["mean_est"],
            "mean_estimate_minus_generating_slope":r["bias"], "empirical_sd":r["sd_est"],
            "mean_se":format(float(r["se_sd"])*float(r["sd_est"]),".13g"),
            "mean_se_over_empirical_sd":r["se_sd"],"interval_n":r["ci_n"],
            "interval_fraction_including_zero":r["inclusion"], "source_version":r["versions"]})
    assert len(rows) == 8*2*4*2 == 128
    for case in SCENARIOS:
        for target in TARGETS:
            for n in COUNTS:
                m, b = (rows[case,target,n,w] for w in WALD)
                assert all(m[f] == b[f] for f in ("case","target","estimate_n","mean_est","sd_est"))
    plotted = {
        "z": ["BASELINE", "DONOR_INDEPENDENT", "DONOR_MAGNITUDE", "DONOR_DIRECTIONAL"],
        "x": ["BASELINE", "CELL_INDEPENDENT", "CELL_MAGNITUDE", "CELL_DIRECTIONAL", "EXTRA_NB_NOISE"],
    }
    for row in data:
        row["shown_in_figure_s4"] = int(row["donors"] in (30,200) and row["scenario"] in plotted[row["target"]])
    assert sum(r["shown_in_figure_s4"] for r in data)==36
    with (OUT / "data-s5-dispersion.csv").open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=data[0].keys())
        writer.writeheader()
        writer.writerows(sorted(data,key=lambda v:(list(SCENARIOS).index(v["scenario"]), v["donors"], v["target"],v["test"])))

    lines = [r"\documentclass[10pt,letterpaper]{article}",
             r"\usepackage[margin=.72in,top=.72in,bottom=.68in]{geometry}",
             r"\usepackage[T1]{fontenc}\usepackage{lmodern,microtype,tikz}\usetikzlibrary{plotmarks}",
             r"\definecolor{ink}{HTML}{223C39}\definecolor{teal}{HTML}{09675E}\definecolor{slate}{HTML}{485463}\definecolor{rule}{HTML}{CBD6D3}",
             r"\setlength{\parindent}{0pt}\pagestyle{empty}\linespread{1.06}",
             r"\begin{document}\color{ink}",
             r"{\sffamily\bfseries\color{teal}Figure S4}\par\vspace{4pt}",
             r"{\LARGE\bfseries Null rejection under heterogeneous dispersion}\par\vspace{5pt}",
             r"Independent donors with mean-one gamma donor and cell multipliers. In each scenario, the expected count is 0.5 at every value of the donor and cell predictors.\par\vspace{7pt}",
             r"\begin{tikzpicture}[x=1cm,y=1cm,font=\small\sffamily]",
             r"\draw[color=slate,line width=.8pt] (0,0)--(.6,0);\draw[slate,fill=white,line width=.8pt] (.24,-.06) rectangle (.36,.06);",
             r"\node[anchor=west] at (.73,0) {JLN model-based Wald};",
             r"\draw[color=teal,line width=.9pt] (6.05,0)--(6.65,0);\fill[teal] (6.35,0) circle (.073);",
             r"\node[anchor=west] at (6.79,0) {JLN donor-robust Wald};",
             r"\end{tikzpicture}\par\vspace{3pt}"]
    labels = {"BASELINE":"Constant variance","DONOR_INDEPENDENT":"Independent of donor predictor",
              "CELL_INDEPENDENT":"Independent of cell predictor",
              "DONOR_MAGNITUDE":r"Increases with $|z|$", "CELL_MAGNITUDE":r"Increases with $|x|$",
              "DONOR_DIRECTIONAL":r"Increases with $z$", "CELL_DIRECTIONAL":r"Increases with $x$",
              "EXTRA_NB_NOISE":"Extra count noise (NB size 1)"}
    for target, subtitle in [("z",r"A\quad Between-donor effect of $z$"), ("x",r"B\quad Within-donor cell effect of $x$")]:
        group=plotted[target]
        lines += [r"{\large\sffamily\bfseries "+subtitle+r"}\par\vspace{2pt}",
                  r"\begin{tikzpicture}[x=1cm,y=1cm,font=\small\sffamily]"]
        height=.78*len(group)
        for j, scen in enumerate(group):
            y=height-.78*(j+.55)
            lines.append(fr"\node[anchor=west,inner sep=0pt] at (0,{y:.3f}) "+"{"+labels[scen]+"};")
        for n,left in [(30,5.0),(200,11.2)]:
            scale=.449
            lines.append(fr"\node[font=\small\sffamily\bfseries] at ({left+6*scale:.3f},{height+.29:.3f}) "+"{"+f"{n} donors"+"};")
            for tick in [0,5,10]:
                x=left+tick*scale
                style="color=ink,dashed,line width=.65pt" if tick==5 else "color=rule,line width=.45pt"
                lines.append(fr"\draw[{style}] ({x:.3f},0)--({x:.3f},{height:.3f});")
                lines.append(fr"\node[anchor=north,inner sep=2pt,font=\footnotesize\sffamily] at ({x:.3f},-.025) "+"{"+str(tick)+r"\%};")
            lines.append(fr"\draw[rule] ({left:.3f},0)--({left+12*scale:.3f},0);")
            for j,scen in enumerate(group):
                y0=height-.78*(j+.55)
                for w in WALD:
                    row=rows[scen,target,n,w]
                    robust=w.endswith("ROBUST");y=y0+(-.12 if robust else .12)
                    lo,hi,pt=(left+100*float(row[c])*scale for c in ("lo","hi","rate"))
                    color="teal" if robust else "slate"
                    lines.append(fr"\draw[{color},line width=.8pt] ({lo:.4f},{y:.4f})--({hi:.4f},{y:.4f});")
                    if robust:
                        lines.append(fr"\fill[teal] ({pt:.4f},{y:.4f}) circle (.065);")
                    else:
                        lines.append(fr"\draw[slate,fill=white,line width=.8pt] ({pt-.055:.4f},{y-.055:.4f}) rectangle ({pt+.055:.4f},{y+.055:.4f});")
        lines += [r"\end{tikzpicture}\par\vspace{5pt}"]
    lines += [r"{\small Points show rejection at $p<0.05$ among 2,000 valid tests per setting on the same JLN fits. Horizontal intervals are pointwise 95\% Wilson Monte Carlo intervals. Dashed lines mark 5\%.}\par\vspace{4pt}",
              r"{\small Each donor contributes 400 cells. The independent donor predictor $z$ and cell predictor $x$ are uniform on $[-1,1]$. Baseline donor and cell multiplier variances are 0.35 and 0.25. In A only donor variance varies. In B only cell variance varies, except for the count-noise control, which adds negative-binomial noise to the baseline. Variances range fourfold under each heterogeneous profile. For the independent profile its values are independent of the tested predictor. See Data S5 for exact counts, full profiles and results at 50 and 100 donors.}\par\end{document}"]
    tex = OUT/"figure-s4-dispersion.tex"
    tex.write_text("\n".join(lines)+"\n")

if __name__=="__main__":
    main()
