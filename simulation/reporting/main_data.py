"""Read the plotted values for Figures 1–3 from the saved simulation summaries."""
import argparse
import csv
import math
import os
import tempfile
from collections import Counter
from pathlib import Path
from statistics import NormalDist

OUT = Path(__file__).resolve().parents[1] / "data"
PROJECT = OUT
DEFAULT_INTEGRATION = OUT / "integrated"
METHODS = {
    "JLN_WALD_ROBUST": "sc-RoPE JLN, donor-robust Wald",
    "NEBULA_LN_MODEL_WALD": "Native NEBULA-LN, model-based Wald",
    "EDGER_NATIVE_ROBUST_QL_F": "edgeR donor pseudobulk, robust QL F",
    "PGMM_WALD_ROBUST": "sc-RoPE PGMM, donor-robust Wald",
    "PGMM_WALD_MODEL": "sc-RoPE PGMM, model-based Wald",
}
BASE = tuple(METHODS)[:3]
FG = ("JLN_WALD_ROBUST", "PGMM_WALD_ROBUST", "NEBULA_LN_MODEL_WALD")
COUNTS = [30, 50, 100, 200]


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def wilson(k, n):
    z = NormalDist().inv_cdf(.975)
    rate = k / n
    den = 1 + z*z/n
    center = (rate + z*z/(2*n)) / den
    span = z*math.sqrt(rate*(1-rate)/n + z*z/(4*n*n)) / den
    return max(0, center-span), min(1, center+span)


def assemble(integration):
    scientific = integration / "tables/candidate_scientific_results.csv"
    subset = PROJECT / "main/fg-counts.csv"
    keyed = {(r["panel"], r["case"], r["target"], r["method_route"]): r for r in read_csv(scientific)}
    fg = {(r["case"], r["route"]): r for r in read_csv(subset)}
    out = []

    def record(panel, case, n, target, route, setting, fc, match, row, source, source_id, origin):
        k, valid = int(row["rejected"]), int(row["available"])
        lo, hi = wilson(k, valid)
        assert 0 <= k <= valid <= int(row["planned"])
        if "lo" in row:
            assert abs(lo-float(row["lo"])) < 1.e-7 and abs(hi-float(row["hi"])) < 1.e-7
        out.append(dict(
            main_panel=panel, setting=setting, case_id=case, total_donors=n, target=target,
            generating_fold_change=fc, matching_null_case=match, method=METHODS[route], method_route=route,
            threshold=0.05, planned_datasets=int(row["planned"]), valid_tests=valid, rejected=k,
            rejection_fraction=round(k/valid, 9), mc_standard_error=round(math.sqrt((k/valid)*(1-k/valid)/valid), 9),
            wilson95_lower=round(lo, 9), wilson95_upper=round(hi, 9),
            source_display=source_id, source_file=os.path.relpath(source, OUT), result_origin=origin))

    def rows(panel, table, case, n, target, routes, setting, fc=1.0, null=None):
        for route in routes:
            r = keyed[table,case,target,route]
            record(panel,case,n,target,route,setting,fc,null or case,r,scientific,table,r["version_role"])

    for n in COUNTS:
        for panel,family in [("1A","GAMMA"),("1B","LOGNORMAL")]:
            case = f"FIN26_{family}_REF_N{n:03d}_NULL"
            rows(panel,"SIM-REFERENCE-P02",case,n,"z",BASE,f"{family.lower()} donor reference")
    for nu in ("0p1","1"):
        for cellvar in ("0p1","1"):
            case = f"EXT26_DISP_LOGNORMAL_V{nu}_PHI{cellvar}_N200_NULL"
            rows("1C","SIM-DISPERSION-GRID-P02",case,200,"z",BASE[:2],
                 f"lognormal donor; nu={nu.replace('p','.')}, 1/gamma={cellvar.replace('p','.')}")
    for n in COUNTS:
        null = f"EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N{n:03d}_NULL"
        medium = "centered medium hidden donor and cell effects"
        rows("2A","SIM-HIDDEN-P06",null,n,"z",BASE,medium)
        rows("2B","SIM-HIDDEN-P08",f"EXT26_GAMMA_BOTH_STRONG_MP_N{n:03d}_NULL",n,"z",BASE,
             "centered extreme hidden donor and cell effects")
        rows("2C","SIM-HIDDEN-P06",null,n,"z",BASE,medium)
        for suffix,fc in (("Z120",1.2),("Z150",1.5)):
            rows("2C","SIM-POWER-P02",null.replace("NULL",suffix),n,"z",BASE,medium,fc,null)
        rows("2D","SIM-HIDDEN-P05",null,n,"x",("PGMM_WALD_MODEL","PGMM_WALD_ROBUST"),medium)
    for panel,suffix,target,setting in (
        ("3A",105,"z","constant donor variance"),("3A",106,"z","covariate-dependent donor variance"),
        ("3B",102,"x","zero donor slope variance"),("3B",103,"x","omitted donor slope with variance one")):
        case = f"FOCUSED_{suffix}"
        for route in FG:
            origin = "frozen native comparator" if route.startswith("NEBULA") else "scRoPE rerun"
            record(panel,case,100,target,route,setting,1.0,case,fg[case,route],subset,
                   "aligned 1,000-input prefix",origin)

    expected = {"1A":12,"1B":12,"1C":8,"2A":12,"2B":12,"2C":36,"2D":8,"3A":6,"3B":6}
    assert Counter(r["main_panel"] for r in out) == expected
    assert len({(r["main_panel"],r["case_id"],r["method_route"]) for r in out}) == len(out)
    assert all(r["valid_tests"] == 1000 for r in out if r["main_panel"] == "2C")
    order = dict(zip(METHODS, range(len(METHODS))))
    return sorted(out, key=lambda r:(r["main_panel"],r["total_donors"],r["case_id"],order[r["method_route"]]))


