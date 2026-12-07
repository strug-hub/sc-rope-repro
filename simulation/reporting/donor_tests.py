"""Typeset Supplementary Table S3 from the calibration and precision results."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import sys
ROOT = Path(__file__).resolve().parents[1]
HERE = Path(sys.argv[1])
DATA = ROOT / "data"
METHODS = ("JLN_WALD_ROBUST", "PGMM_WALD_ROBUST", "PGMM_WALD_MODEL")


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def percent(fraction):
    return str((Decimal(str(fraction)) * 100).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def entry(rejected, valid, lo, hi):
    rejected, valid = int(rejected), int(valid)
    rate = percent(Decimal(rejected) / Decimal(valid))
    return (r"\shortstack[r]{" + rate + r" \,[" + percent(lo) + "--" + percent(hi) + r"]\\[-1pt]"
            + f"{rejected:,}/{valid:,}" + "}")


def make_row(index, case, labels, fields):
    values = [entry(*(index[case, method][f] for f in fields)) for method in METHODS]
    return " & ".join([*labels, *values]) + r"\\[3pt]"


def main():
    calibration = read_csv(DATA / "calibration/Data-S1-calibration.csv")
    precision = read_csv(DATA / "estimation/data-s2b-precision.csv")
    a = {(r["case_id"], r["method_route"]): r for r in calibration if r["target_coordinate"] == "z"}
    b = {(r["case"], r["method_route"]): r for r in precision if r["target"] == "z"}
    rows = [r"""% Percentages and intervals are rounded from unrounded source values.
\begin{table}[p]
\centering
\caption{Donor-level null rejection and detection with JLN and PGMM.}\label{tab:sim-s8}
\begingroup\fontsize{9}{11}\selectfont
\setlength{\tabcolsep}{2pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rlrrrr@{}}
\toprule
\multicolumn{3}{c}{} & \multicolumn{3}{c}{\SimHead{Rejection, \% [95\% Monte Carlo interval]}}\\
\cmidrule(l){4-6}
\SimHead{Donors} & \SimHead{Cells/donor} & \SimHead{\shortstack[r]{Fold\\change}} &
\SimRobust{\shortstack[r]{Donor-robust\\JLN}} & \SimRobust{\shortstack[r]{Donor-robust\\PGMM}} &
\SimHead{\shortstack[r]{Model-based\\PGMM}}\\
\midrule
\multicolumn{6}{@{}l}{\SimHead{\textit{A. Moderate hidden donor and cell variation}}}\\[4pt]"""]
    for n in (30, 50, 100, 200):
        case = f"EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N{n:03d}_NULL"
        rows.append(make_row(a, case, [str(n), r"$\sim$400", "1.0"],
                             ["reject_p_lt_0p05", "valid_tests", "wilson_95_low", "wilson_95_high"]))
    rows.append(r"\midrule\multicolumn{6}{@{}l}{\SimHead{\textit{B. Equal or unequal cell counts across donors}}}\\[4pt]")
    for case, size in (("FOCUSED_088", "400"), ("FOCUSED_089", "Unequal"),
                       ("FOCUSED_090", "Unequal"), ("FOCUSED_091", "Unequal")):
        design = b[case, METHODS[0]]
        rows.append(make_row(b, case, [design["donors"], size, design["fold_change"]],
                             ["rejected", "available", "rejection_wilson_lo", "rejection_wilson_hi"]))
    rows.append(r"""\bottomrule
\end{tabular*}
\par\smallskip\begin{minipage}{\linewidth}\raggedright\fontsize{9}{11}\selectfont
Entries give the percentage of valid donor-level Wald tests with \(p<0.05\),
the pointwise 95\% Wilson Monte Carlo interval in brackets, and the number
rejected over the number valid. A fold change of 1 gives null rejection.
Larger fold changes give detection of a nonzero donor effect.
\end{minipage}
\par\smallskip\begin{minipage}{\linewidth}\raggedright\fontsize{9}{11}\selectfont
Panel A uses the mean-preserving design in Figure~\ref{fig:sim-latent}A, with
1,000 datasets per donor count. At 200 donors, PGMM returned 999 valid tests.
Panel B uses the designs in Supplementary Note~S3.3, with 40,000 cells per dataset.
In the unequal allocation, donors contribute 40, 160, 400 or 1,000 cells, with both
donor groups equally represented at each size. Each null uses 4,000 datasets and each
alternative uses 1,500. The two PGMM tests use the same fitted donor coefficient.
\end{minipage}
\endgroup
\end{table}""")
    (HERE / "table-s3.tex").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
