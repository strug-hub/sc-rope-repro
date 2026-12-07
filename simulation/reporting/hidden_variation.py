"""Build the hidden-variation table and verify the test-availability denominators."""
import csv
import math
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import sys
ROOT = Path(__file__).resolve().parents[1]
HERE = Path(sys.argv[1])
PROJECT = HERE.parent
DATA = ROOT / "data"
JLN, PGMM = "JLN_WALD_ROBUST", "PGMM_WALD_ROBUST"
LN, EDGER = "NEBULA_LN_MODEL_WALD", "EDGER_NATIVE_ROBUST_QL_F"
COLS = [(t, m) for t, ms in (("z", [JLN, PGMM, LN, EDGER]), ("x", [JLN, PGMM, LN])) for m in ms]
LEVELS = [(math.log(1.1), r"\log(1.1)"), (math.log(1.25), r"\log(1.25)"),
          (math.log(2), r"\log(2)"), (2.0, "2")]
SOURCES = [("DONOR", "Donor only"), ("CELL", "Cell only"), ("BOTH", "Both")]

def read(name):
    with (DATA/name).open(newline="") as stream:
        return list(csv.DictReader(stream))

def percent(k, n, digits):
    return str((Decimal(100)*k/n).quantize(Decimal(digits), rounding=ROUND_HALF_UP))

def add(cohorts, key, planned, valid):
    counts = int(planned), int(valid)
    if key in cohorts:
        assert cohorts[key] == counts, key
    cohorts[key] = counts

def make_hidden_variation_table(rows, cohorts):
    index = {}
    for r in rows:
        if r["mechanism"] not in dict(SOURCES) or (r["target_coordinate"],r["method_route"]) not in COLS:
            continue
        t = max(float(r["added_donor_log_variance"]),float(r["added_cell_log_variance"]))
        key = r["centering"], r["mechanism"], t, int(r["donors"]), r["target_coordinate"], r["method_route"]
        assert key not in index and int(r["planned_calls"])==1000, key
        index[key] = r
    body = []
    used = set()
    for panel, center, title in [("A","MEAN_PRESERVING","Mean-preserving random effects"),
                                 ("B","UNCENTERED","Random effects centered at zero on the log scale")]:
        body.extend([r"\begin{table}[p]\centering"])
        if panel=="A":
            body.append(r"\caption{Null rejection by source, strength and centering of hidden variation.}\label{tab:sim-hidden-grid}")
        else:
            body.append(r"\noindent\textbf{Table~\ref{tab:sim-hidden-grid} (continued).}\par\smallskip")
        body.extend([r"\begingroup\fontsize{9}{11}\selectfont\setlength{\tabcolsep}{2pt}",
                     r"\noindent\makebox[\linewidth][l]{\SimHead{\textit{"+panel+". "+title+r"}}}\par\smallskip",
                     r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrrrrr@{}}\toprule",
                     r" & & & \multicolumn{4}{c}{\SimHead{Donor null rejection (\%)}} & \multicolumn{3}{c}{\SimHead{Cell null rejection (\%)}}\\",
                     r"\cmidrule(lr){4-7}\cmidrule(l){8-10}",
                     r"\SimHead{\shortstack[l]{Added log\\variance}} & \SimHead{Source} & \SimHead{Donors} & \SimRobust{JLN} & \SimRobust{PGMM} & \SimHead{\shortstack{NEBULA-\\LN}} & \SimHead{edgeR} & \SimRobust{JLN} & \SimRobust{PGMM} & \SimHead{\shortstack{NEBULA-\\LN}}\\\midrule"])
        for li,(t,formula) in enumerate(LEVELS):
            if li: body.append(r"\midrule")
            for si,(source,label) in enumerate(SOURCES if li<2 else SOURCES[-1:]):
                if si: body.append(r"\addlinespace[1pt]")
                for n in (30,50,100,200):
                    values=[r"\("+formula+r"\)" if n==30 and si==0 else "", label if n==30 else "", str(n)]
                    for target,method in COLS:
                        key=center,source,t,n,target,method
                        if key not in index:
                            assert method==PGMM and (source!="BOTH" or li in (0,3)), key
                            values.append(r"\textemdash")
                            continue
                        r=index[key]; used.add(key)
                        k,v=int(r["reject_p_lt_0p05"]),int(r["valid_tests"])
                        assert 0<=k<=v and abs(k/v-float(r["rejection_probability"]))<1e-9
                        values.append(percent(k,v,"0.1")+{1000:"",999:r"\textsuperscript{a}",992:r"\textsuperscript{b}"}[v])
                        add(cohorts,(r["source_group"],r["case_id"],target,method),r["planned_calls"],v)
                    body.append(" & ".join(values)+r"\\")
        body.extend([r"\bottomrule\end{tabular*}\par\smallskip",
                     r"\begin{minipage}{\linewidth}\raggedright\fontsize{9}{11}\selectfont Each setting used 1,000 datasets. Entries give percentages of valid tests with \(p<0.05\). The denominator is 1,000 unless marked \textsuperscript{a}999 or \textsuperscript{b}992. A dash denotes an unallocated test. JLN and PGMM use donor-robust Wald tests, NEBULA-LN its model-based Wald test, and edgeR its donor pseudobulk test. The stated log variance applies to each active level. Figure~\ref{fig:sim-s2} shows pointwise 95\% Monte Carlo intervals for the displayed 200-donor comparisons.\end{minipage}",
                     r"\endgroup\end{table}\clearpage"])
    assert used==set(index) and len(used)==352, len(used)
    (HERE/"table-hidden-variation.tex").write_text("\n".join(body)+"\n")

def main():
    cohorts = {}
    for r in read("accounting/Data-S3-scientific-cohorts.csv"):
        add(cohorts,(r["allocation_view"],r["scenario"],r["target"],r["test"]),r["planned"],r["valid_p"])
    for r in read("accounting/Data-S3-optional-null-tests.csv"):
        add(cohorts,("diagnostic",r["case"],r["target"],r["test"]),r["planned"],r["valid"])
    cal=read("calibration/Data-S1-calibration.csv")
    for r in cal:
        if (r["case_id"].startswith("EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N") and r["target_coordinate"]=="z"
                and r["method_route"] in (JLN,PGMM,"PGMM_WALD_MODEL")):
            add(cohorts,(r["source_group"],r["case_id"],"z",r["method_route"]),r["planned_calls"],r["valid_tests"])
    for r in read("estimation/data-s2b-precision.csv"):
        if (r["case"] in ("FOCUSED_088","FOCUSED_089","FOCUSED_090","FOCUSED_091") and r["target"]=="z"
                and r["method_route"] in (JLN,PGMM,"PGMM_WALD_MODEL")):
            add(cohorts,(r["group"],r["case"],"z",r["method_route"]),r["planned_calls"],r["available"])
    make_hidden_variation_table(cal,cohorts)
    # Different views of the reference design can use the same datasets.
    # Reconcile the shortfalls per test without pooling those views.
    expected = {
        "FIN26_GAMMA_REF_N050_NULL": {"JLN": 2},
        "FIN26_GAMMA_REF_N200_NULL": {"JLN": 8},
        "EXT26_DISP_GAMMA_V1_PHI1_N200_NULL": {"JLN": 8},
        "FIN26_LOGNORMAL_REF_N200_NULL": {"JLN": 3, "HL": 3, "NEBULA": 3},
        "EXT26_DISP_LOGNORMAL_V1_PHI1_N200_NULL": {"JLN": 3},
        "EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N200_NULL": {"PGMM": 1},
        "EXT26_GAMMA_BOTH_MIDDLE_NMP_N050_NULL": {"PGMM": 1},
        "EXT26_GAMMA_BOTH_STRONG_NMP_N050_NULL": {"JLN": 1, "EDGER": 8},
    }
    found = defaultdict(dict)
    for (allocation, case, coefficient, method), (planned, valid) in cohorts.items():
        if allocation != "diagnostic" and planned != valid:
            fit = method.split("_")[0]
            assert planned == 1000 and expected[case][fit] == planned - valid
            found[case][fit] = planned - valid
    assert dict(found) == expected, found
    diagnostic = read("accounting/Data-S3-optional-null-tests.csv")
    for test, wanted in (("Wald",(96000,32,4,95964)), ("Score",(96000,32,51,95917)), ("Pace",(96000,32,131,95837))):
        counts = tuple(sum(int(r[k]) for r in diagnostic if r["test"]==test)
                       for k in ("planned","held_prefit","returned_no_valid_p","valid"))
        assert counts == wanted, (test, counts)
    
if __name__ == "__main__":
    main()
