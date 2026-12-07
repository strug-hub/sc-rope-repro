"""Fill the layouts for Supplementary Tables S2–S8 with the published results."""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
REFERENCE = ROOT / "reference/tables"
END = r"\\"
ROW = re.compile(r"^\s*(?:\d|&\s*(?:\d|edgeR)|Balanced counts|Unequal counts|Low donor variation)")


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def optional_tests(records):
    lookup = {(r["case"],r["target"],r["test"]):r for r in records}
    output = []
    for i in range(1,13):
        entries = []
        for target in ("x","z"):
            for test in ("Wald","Score","Pace"):
                r = lookup[f"FOCUSED_{i:03d}",target,test]
                k,n = int(r["rejected"]),int(r["valid"])
                entries.append(r"\shortstack{" + f"{100*k/n:.1f}" + r"\\[-1pt]{\fontsize{8.5}{10}\selectfont " + f"{k:,}/{n:,}" + "}}")
        output.append(" & ".join([r["donors"],*entries])+END)
    return output


def data_lines(text):
    return [line for line in text.splitlines() if "&" in line and ROW.match(line)]


def fill_layout(text, body):
    new = iter(body)
    result = []
    for line in text.splitlines(keepends=True):
        result.append(next(new)+"\n" if "&" in line and ROW.match(line) else line)
    assert next(new, None) is None
    return "".join(result)


def build(out, tmp):
    optional = rows(DATA / "accounting/Data-S3-optional-null-tests.csv")
    body = []
    for name, count in (("table-s2-estimation.tex",24), ("table-s3.tex",8),
                         ("table-s3-devil.tex",12), ("table-s4-disagreement.tex",16)):
        block = data_lines((tmp / name).read_text())
        assert len(block) == count
        body.extend(block)
    body.extend(optional_tests(optional))
    layout = (REFERENCE / "simulation-tables.tex").read_text()
    (out / "simulation-tables.tex").write_text(fill_layout(layout, body))
    hidden = (tmp / "table-hidden-variation.tex").read_text().replace(
        r"\noindent\textbf{Table~\ref{tab:sim-hidden-grid}",
        "\\phantomsection\\label{panel:hidden-log-centered}\n"+r"\noindent\textbf{Table~\ref{tab:sim-hidden-grid}")
    (out / "table-hidden-variation.tex").write_text(hidden)
    table = (REFERENCE/"table-availability.tex").read_text().splitlines(keepends=True)
    calibration = {(r["case_id"],r["method_route"]):r for r in
                   rows(DATA / "calibration/Data-S1-calibration.csv") if r["target_coordinate"]=="z"}
    reference = "FIN26_"
    hidden = "EXT26_"
    shortfalls = [
        (reference + "GAMMA_REF_N050_NULL","JLN_WALD_ROBUST"),
        (reference + "GAMMA_REF_N200_NULL","JLN_WALD_ROBUST"),
        (reference + "LOGNORMAL_REF_N200_NULL","JLN_WALD_ROBUST"),
        (reference + "LOGNORMAL_REF_N200_NULL","HL_WALD_ROBUST"),
        (reference + "LOGNORMAL_REF_N200_NULL","NEBULA_HL_MODEL_WALD"),
        (hidden + "NEXT_GAMMA_BOTH_MEDIUM_MP_N200_NULL","PGMM_WALD_ROBUST"),
        (hidden + "GAMMA_BOTH_MIDDLE_NMP_N050_NULL","PGMM_WALD_ROBUST"),
        (hidden + "GAMMA_BOTH_STRONG_NMP_N050_NULL","JLN_WALD_ROBUST"),
        (hidden + "GAMMA_BOTH_STRONG_NMP_N050_NULL","EDGER_NATIVE_ROBUST_QL_F")]
    indices = [i for i,line in enumerate(table) if re.match(r"^(?:JLN|PGMM|Corrected HL|NEBULA-HL|edgeR) & (?:50|200) &",line)]
    assert len(indices)==len(shortfalls)
    for i,key in zip(indices,shortfalls):
        r = calibration[key]
        n,valid = int(r["planned_calls"]),int(r["valid_tests"])
        cells = table[i].split(" & ")
        table[i]=" & ".join([cells[0],r["donors"],f"{n:,}",f"{valid:,}",f"{n-valid:,}",cells[-1]])
    for test,label in zip(("Wald","Score","Pace"),(r"\SimRobust{Donor-robust Wald}","Adjusted score","Adjusted ratio")):
        entries=[r for r in optional if r["test"]==test]
        n,v,h,u=[sum(int(r[k]) for r in entries) for k in ("planned","valid","held_prefit","returned_no_valid_p")]
        assert n-v==h+u
        i=next(i for i,line in enumerate(table) if line.startswith(label+" & "))
        table[i]=" & ".join([label,*[f"{k:,}" for k in (n,v,n-v,h,u)]])+END+"\n"
    avail=rows(DATA / "integrated/tables/availability.csv")
    routes=rows(DATA / "integrated/tables/selected_routes_by_call.csv")
    for workflow,label in (("JLN_PRIMARY","JLN"),("CORRECTED_HL","Corrected HL"),("PGMM","PGMM")):
        r=next(r for r in avail if (r["scope"],r["clock"],r["workflow"])==("FOCAL","FOCAL_WALD",workflow))
        recover=sum(int(r["distinct_calls"]) for r in routes if
                    (r["scope"],r["clock"],r["workflow"],r["source"])==("FOCAL","FOCAL_WALD",workflow,"recovery"))
        n,h,a,valid=[int(r[k]) for k in ("planned","held","attempted","calls_any_requested_p")]
        u=a-valid
        indices=[i for i,line in enumerate(table) if line.startswith(label+" & ")]
        table[indices[-1]]=" & ".join([label,*[f"{k:,}" for k in (n,h,a,recover)],
                                      f"{u:,} ({100*u/a:.4f})" if u else "0 (0)"])+END+"\n"
    (out / "table-availability.tex").write_text("".join(table))
