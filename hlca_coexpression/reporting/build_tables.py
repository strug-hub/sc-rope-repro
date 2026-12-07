"""Prepare the HLCA supplementary tables from the frozen scRoPE v0.4.1 fits."""
import json
import math

from settings import HERE, PRIMARY_ONLY, read_results
SPECS = dict(R0_reference="Primary", R1_dataset="Dataset indicators", R2_quality="Cell quality",
             R4_log_cftr="Log-transformed CFTR", R5_state="Expression PCs",
             S0_smoking_reference="Smoking-known reference", S1_smoking_adjusted="Smoking indicators")
CT = {"respiratory basal cell":"Respiratory basal cells","club cell":"Club cells",
      "pulmonary alveolar type 2 cell":"Alveolar type 2 cells",
      "epithelial cell of lower respiratory tract":"Lower respiratory tract epithelium",
      "epithelial cell of alveolus of lung":"Alveolar epithelium","ionocyte":"Ionocytes"}
REF = "R0_reference"
SMK = "S0_smoking_reference"
SMKADJ = "S1_smoking_adjusted"

def read(name):
    return read_results(name)

def numeric(r, key):
    return float(r[key]) if r[key] not in ("", "NA") else None

def qstr(v):
    n=float(v)
    if n<0.001:
        a,b=f"{n:.1e}".split("e")
        return "$"+a+r"\!\times\!10^{"+str(int(b))+"}$"
    return f"\u0024{n:.3f}\u0024"

def tr(*items):
    return " & ".join(map(str,items))+r" \\"

def group(title,n):
    return r"\addlinespace[3pt]\multicolumn{"+str(n)+r"}{@{}l}{\textcolor{HLCAnavy}{\textbf{"+title+r"}}} \\"

def write_table(name,lines):
    (HERE/name).write_text("\n".join(lines)+"\n")

rows=[r for r in read("results_long_686.csv") if r["arm"]=="v041_selected"]
if PRIMARY_ONLY:
    SPECS = {REF: SPECS[REF]}
    rows = [r for r in rows if r["specification_id"] == REF]
specs={s:{r["request_id"]:r for r in rows if r["specification_id"]==s} for s in SPECS}
primary=specs[REF]
screen=read("eligibility_130.csv")
if not PRIMARY_ONLY:
    routes={(r["specification_id"],r["request_id"]):r for r in read("recovery_routes_343.csv")}
    assert len(rows) == len(routes) == 343
assert len(primary) == 49 and all(set(v) == set(primary) for v in specs.values())
assert len(screen)==len({(r["cell_type"],r["gene"]) for r in screen})==130
assert {(r["cell_type"],r["gene"]) for r in primary.values()}=={(r["cell_type"],r["gene"]) for r in screen if r["in_fixed49"]=="TRUE"}
assert all((min(float(r["modifier_pct_raw"]),float(r["cftr_pct_raw"]))>5)==(r["in_fixed49"]=="TRUE") for r in screen)
if not PRIMARY_ONLY:
    avail={r["specification_id"]:r for r in read("availability_summary.csv") if r["arm"]=="v041_selected"}
    model={r["specification_id"]:r for r in read("robust_vs_model_summary.csv") if r["arm"]=="v041_selected"}
for s,records in specs.items():
    assert all(r["available"]==r["paired_available"] for r in records.values())
    for pcol,qcol in [("p","q_global49"),("model_p","model_q_common49")]:
        ordered=sorted(records.values(),key=lambda r:float(r[pcol] or 1))
        q=1.
        for rank in range(49,0,-1):
            r=ordered[rank-1]
            q=min(q,49*float(r[pcol] or 1)/rank)
            assert math.isclose(q,float(r[qcol]),rel_tol=1e-11)
    for r in records.values():
        assert (r["gene"],r["cell_type"])==(primary[r["request_id"]]["gene"],primary[r["request_id"]]["cell_type"])
        if r["available"]=="TRUE":
            for se,lo,hi in [("robust_se","ci_lower","ci_upper"),("model_se","model_ci_lower","model_ci_upper")]:
                half=1.95996398454*float(r[se])
                assert math.isclose(float(r[lo]),float(r["beta"])-half,abs_tol=1e-8)
                assert math.isclose(float(r[hi]),float(r["beta"])+half,abs_tol=1e-8)
        else:
            assert s=="R1_dataset" and all(not r[k] for k in ["beta","p","model_p","robust_se","model_se","ci_lower","ci_upper"])
source={r["request_id"]:r for r in read("R0_selected_49.csv")}
assert source==primary

tabstyle=r"\begingroup\fontsize{9}{10.8}\selectfont\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.08}"
endtab=r"\bottomrule\end{tabular*}\endgroup"
primary_lines=[]
for page,groups in enumerate((list(CT)[:3],list(CT)[3:])):
    primary_lines += [r"\begin{table}[p]\centering"]
    if page==0:
        primary_lines += [r"\caption{Primary within-donor CFTR associations in 49 gene--cell-type pairs.}\label{tab:hlca-supp-primary}"]
    else:
        primary_lines += [r"{\raggedright\small\textbf{Table~\ref{tab:hlca-supp-primary} (continued).} Primary within-donor CFTR associations.\par}\smallskip"]
    primary_lines += [tabstyle,r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}\toprule",
          tr("","",r"\multicolumn{2}{c}{Standard error}","",r"\multicolumn{2}{c}{BH $q$}"),
          r"\cmidrule(lr){3-4}\cmidrule(l){6-7}",tr("Modifier","Slope","Model","Robust",r"Robust 95\% CI","Model","Robust"),r"\midrule"]
    for ct in groups:
        subset=sorted((r for r in primary.values() if r["cell_type"]==ct),key=lambda r:r["gene"])
        support,={(int(r["n_donors"]),int(r["n_cells"])) for r in subset}
        primary_lines.append(group(CT[ct]+r" \normalfont("+f"{support[0]} donors, {support[1]:,} cells)",7))
        for r in subset:
            ci="$["+f"{float(r['ci_lower']):.2f}"+r",\,"+f"{float(r['ci_upper']):.2f}"+"]$"
            primary_lines.append(tr(r"\textit{"+r["gene"]+"}",*[f"\u0024{float(r[c]):.2f}\u0024" for c in ("beta","model_se","robust_se")],ci,qstr(r["model_q_common49"]),qstr(r["q_global49"])))
    primary_lines.append(endtab)
    if page==0:
        primary_lines.append(r"\HLnote{Slopes give the log fold change in expected modifier count per additional CFTR UMI per 1,000 total UMIs relative to the donor mean, adjusting for sex and anatomical region. Both Wald tests use the same fit. Intervals are pointwise. Benjamini--Hochberg (BH) adjustment uses 49 pairs separately for each test.}")
        primary_lines.append(r"\HLnote{In the initial analysis, 103 of the 130 candidate pairs passed the preliminary gene-level expression screen and yielded fitted summaries. Of those 103, 54 failed the stricter cell-type screen requiring more than 5\% detection for each gene. The 27 pairs without fitted summaries also failed this criterion. The 49 eligible pairs form the testing family in each analysis reported here.}")
    else:
        primary_lines.append(r"\HLnote{The 439 ionocytes had a median of five cells per donor. The two ionocyte findings with donor-robust $q<0.05$ used fits with donor variance fixed near zero and are exploratory.}")
    primary_lines.extend([r"\end{table}\clearpage"])
write_table("hlca-primary-results.tex",primary_lines)
if PRIMARY_ONLY:
    raise SystemExit(0)

def hits(rs):
    return {k for k,r in rs.items() if r["available"]=="TRUE" and float(r["q_global49"])<.05}

summary=[r"\begin{table}[p]\centering",r"\caption{Test availability and changes in CFTR associations across seven HLCA analyses.}\label{tab:hlca-supp-sensitivity}",tabstyle,
         r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}\toprule",group("A. Test availability and BH decisions",7),
         tr("",r"\multicolumn{3}{c}{Test availability}",r"\multicolumn{2}{c}{Donor-robust}","Model-based"),r"\cmidrule(lr){2-4}\cmidrule(lr){5-6}\cmidrule(l){7-7}",
         tr("Analysis","Native","Recovered","Unavailable","$q<0.05$",r"$q\geq0.05$","$q<0.05$"),r"\midrule"]
for s,label in SPECS.items():
    rs=specs[s]
    a=avail[s]
    vals=[sum(r["source"]==v for r in rs.values()) for v in ("native","recovery","unavailable")]
    assert vals==[int(a[k]) for k in ("native","recovered","unavailable")]
    n=sum(vals[:2]); returned=len(hits(rs))
    m=sum(r["available"]=="TRUE" and float(r["model_q_common49"])<.05 for r in rs.values())
    assert (returned,m,n)==(int(a["BH49_below_005"]),int(model[s]["model_BH49_below_005"]),int(model[s]["paired"]))
    if s==SMK: summary.append(r"\addlinespace[3pt]")
    summary.append(tr(label,*vals,returned,n-returned,m))
summary.extend([endtab,r"\par\vspace{12pt}",tabstyle,r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}\toprule",
 group("B. Changes in donor-robust findings across sensitivity analyses",6),
 tr("",r"\multicolumn{4}{c}{Reference findings}","Additional"),r"\cmidrule(lr){2-5}",
 tr("Comparison","Total","Still significant",r"$q\geq0.05$","Unavailable","findings"),r"\midrule"])
for s,label in list(SPECS.items())[1:]:
    rs=specs[s]
    ref=hits(specs[SMK if s==SMKADJ else REF]); new=hits(rs)
    missing={k for k,r in rs.items() if r["available"]!="TRUE"}
    values=[len(ref),len(ref&new),len(ref-new-missing),len(ref&missing),len(new-ref)]
    assert sum(values[1:4])==values[0] and values[1]+values[4]==len(new)
    if s==SMK: summary.append(r"\addlinespace[3pt]")
    summary.append(tr(label,*values))
summary.extend([endtab,r"\HLnote{Each analysis retains 49 pairs for BH adjustment. Unavailable tests enter adjustment with an internal value of one and have no reported $p$- or $q$-value. Native and recovered columns count available tests before recovery and those added by recovery, respectively. Of the 11 datasets with AT2 cells, two contributed one cell each and a third contributed seven. Neither \textit{SLC26A9} nor \textit{SLC6A14} was detected in any of those nine cells.}",
 r"\HLnote{In B, the reference is the primary analysis (18 findings), except for smoking indicators, which use the smoking-known reference (19). Additional findings are pairs newly below $q<0.05$. The expression-PC analysis conditions on three expression principal components. The accompanying HLCA workbook gives the pair-level results, fit routes and expression screen.}",r"\end{table}\clearpage"])
write_table("hlca-sensitivity-results.tex",summary)

headers=["Analysis","Modifier","Cell type","Pair ID","Robust test status","Donors","Cells","CFTR slope",
         "Robust SE","Robust CI lower","Robust CI upper","Robust p","Robust BH q","Model SE","Model CI lower",
         "Model CI upper","Model p","Model BH q","Fit source","Fit route","Working target","Fixed donor variance",
         "Fixed cell overdispersion","Fit failure reason","Recovery failure reason","Predictor scale"]
fields=["beta","robust_se","ci_lower","ci_upper","p","q_global49","model_se","model_ci_lower","model_ci_upper","model_p","model_q_common49"]
full=[]
for s,label in SPECS.items():
    for r in sorted(specs[s].values(),key=lambda x:(list(CT).index(x["cell_type"]),x["gene"])):
        valid=r["available"]=="TRUE"
        reason=routes[(s,r["request_id"])]
        decision=("Below 0.05" if float(r["q_global49"])<.05 else "At or above 0.05") if valid else "Unavailable"
        full.append([label,r["gene"],r["cell_type"],r["request_id"],decision,int(r["n_donors"]),int(r["n_cells"]),
            *[numeric(r,k) if valid else None for k in fields],r["source"],r["route"],r["sampling_target"],
            numeric(r,"fixed_donor_variance"),numeric(r,"fixed_cell_overdispersion"),r["failure_reason"] or None,
            None if valid else reason["recovery_reason"],"Donor-centered log(1 + CFTR rate)" if s=="R4_log_cftr" else "Donor-centered CFTR rate"])
screenhead=["Modifier","Cell type","Screen result","Screen reason","Donors","Cells","Modifier-positive cells","Modifier detected (%)","CFTR-positive cells","CFTR detected (%)","Feature ID","Pair ID"]
ids={(r["gene"],r["cell_type"]):r["request_id"] for r in primary.values()}
reasons={"CFTR_at_or_below_5pct":"CFTR at or below 5%","modifier_at_or_below_5pct":"Modifier at or below 5%",
         "CFTR_and_modifier_at_or_below_5pct":"Both at or below 5%","expression_passing_fixed_family":"Both above 5%"}
scr=[[r["gene"],r["cell_type"],"Eligible" if r["in_fixed49"]=="TRUE" else "Filtered",reasons[r["primary_exclusion_reason"]],
     int(r["n_donors"]),int(r["n_cells"]),int(r["modifier_nonzero_cells"]),float(r["modifier_pct_raw"])/100,
     int(r["cftr_nonzero_cells"]),float(r["cftr_pct_raw"])/100,r["feature_id"],ids.get((r["gene"],r["cell_type"]))]
     for r in sorted(screen,key=lambda r:(r["cell_type"],r["gene"]))]
(HERE/"sheet-data.json").write_text(json.dumps({"headers":headers,"full":full,"screenhead":screenhead,"screen":scr}))
