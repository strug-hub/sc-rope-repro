"""Rebuild Tables S2–S4, Figure S5 and their Data S2 records from the integrated tables."""
import argparse
import csv
import gzip
import math
from pathlib import Path
import subprocess
import tempfile

DATA = Path(__file__).resolve().parents[1] / "data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--integration", type=Path, default=DATA / "integrated")
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
HERE = args.out
HERE.mkdir(parents=True, exist_ok=True)
source = args.integration
t = source/"tables"
def read(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f))

def index(rows, keys):
    records = {tuple(r[k] for k in keys):r for r in rows}
    assert len(records) == len(rows), keys
    return records

summary = index(read(t/"scientific_case_summaries.csv.gz"), ["group","case","target","method_route"])
paired = index(read(t/"matched_scientific_comparisons.csv"), ["group","case","target","method_route"])
design = index(read(source/"data/design.csv"), ["case"])
timings = index(read(t/"ordinary_timing_by_original_allocation.csv"), ["group","case","workflow"])
J = "JLN_WALD_ROBUST"
P = "PGMM_WALD_ROBUST"
M = "JLN_WALD_MODEL"
V = "DEVIL_NATIVE_MAXP"
N = "NEBULA_LN_MODEL_WALD"
E = "EDGER_NATIVE_ROBUST_QL_F"
def wilson(k, n):
    if not n:
        return ("","")
    z = 1.95996398454
    frac = k/n
    den = 1+z*z/n
    mid = (frac+z*z/(2*n))/den
    half = z*math.sqrt(frac*(1-frac)/n+z*z/(4*n*n))/den
    return max(mid-half,0), min(mid+half,1)

def scientific(group, case, target, route):
    raw = summary[group,case,target,route]
    rec = dict(raw)
    d = design[case,]
    rec["donors"] = d["N"]
    rec["generating_log_effect"] = d["truth_"+target]
    rec["fold_change"] = round(math.exp(float(rec["generating_log_effect"])),6)
    # The two null entries in the aligned design share the same input dataset.
    rec["matched_null_case"] = d["null_case"] or case
    n, k = int(raw["available"]), int(raw["rejected"])
    rec["rejection_wilson_lo"],rec["rejection_wilson_hi"] = wilson(k,n)
    nci = int(raw["ci_n"])
    if nci:
        hits = float(raw["inclusion"])*nci
        assert abs(round(hits)-hits)<1.e-7
        rec["covered"] = round(hits)
        rec["coverage_wilson_lo"],rec["coverage_wilson_hi"] = wilson(rec["covered"],nci)
    else:
        rec["covered"]=rec["coverage_wilson_lo"]=rec["coverage_wilson_hi"]=""
    return rec

def paired_dispersion(group, case, target, pair, other):
    """Check that method SDs use the full set of paired estimates for these designs."""
    first = summary[group, case, target, J]
    second = summary[group, case, target, other]
    count = int(pair["paired_estimates"])
    assert count == int(first["estimate_n"]) == int(second["estimate_n"])
    assert math.isclose(float(first["sd_est"])/float(second["sd_est"]),float(pair["sd_ratio"]),rel_tol=1e-10)
    name = second["workflow"]
    return {"sd_ratio_numerator": "JLN", "sd_ratio_denominator": name,
            "paired_estimates_for_sd_ratio": count,
            "paired_JLN_empirical_sd": first["sd_est"],
            "paired_comparator_empirical_sd": second["sd_est"],
            "percent_lower_JLN_sd": 100*(1-float(pair["sd_ratio"])),
            "percent_lower_JLN_sd_mc95_lo": 100*(1-float(pair["sd_ratio_hi"])),
            "percent_lower_JLN_sd_mc95_hi": 100*(1-float(pair["sd_ratio_lo"]))}

def putcsv(name, rows):
    assert rows and len(rows)==len({tuple(r.values()) for r in rows})
    with (HERE/name).open("w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)

def row(*cells): return " & ".join(str(x) for x in cells)+r" \\"
def pct(v): return f"{100*float(v):.1f}"
def num(v,d=4): return f"{float(v):.{d}f}"
def group_label(label,n): return r"\addlinespace[5pt]\multicolumn{"+str(n)+r"}{l}{\bfseries\color{dark} "+label+r"} \\[1pt]"
def table(cols,lines):
    return "\n".join([r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}"+cols+r"@{}}",r"\toprule",*lines,r"\bottomrule",r"\end{tabular*}"])

PRE=r"""\documentclass[10pt,letterpaper]{article}
\usepackage[T1]{fontenc}\usepackage{lmodern,booktabs,array,xcolor,tikz}
\usepackage[letterpaper,margin=.83in,top=.72in,bottom=.8in]{geometry}
\definecolor{dark}{HTML}{193F39}\definecolor{accent}{HTML}{006C65}\definecolor{muted}{HTML}{405A55}
\pagestyle{empty}\setlength\parindent{0pt}\setlength\parskip{6pt}\setlength\tabcolsep{3pt}
\newcommand{\panel}[1]{\par\vspace{6pt}{\bfseries\color{dark}\large #1}\par\nobreak}
\newcommand{\note}[1]{\par\vspace{3pt}{\small #1}\par}
\newcommand{\labeltop}[1]{{\large\sffamily\bfseries\color{accent}#1}\par\vspace{1pt}}
\newcommand{\heading}[1]{{\LARGE\bfseries\color{dark}#1\par}\vspace{4pt}}
\begin{document}
"""
def publish(stem,label,title,body):
    tex=PRE+r"\labeltop{"+label+"}\n"+r"\heading{"+title+"}\n"+body+r"\end{document}"+"\n"
    path=HERE/(stem+".tex")
    path.write_text(tex)
def medium(n,e): return f"EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N{n:03}_{e}"

# S2: same-root estimation; each alternative is accompanied by its matching null.
out=[]
lines=[row("Donors","Fold",r"Mean $\hat\beta$",r"SD$(\hat\beta)$",r"\multicolumn{2}{c}{Mean SE / SD}",r"\multicolumn{2}{c}{95\% coverage (\%)}",r"\multicolumn{2}{c}{Rejection (\%)}"),
       r"\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(l){9-10}",
       row("","change","","","Model","Robust","Model","Robust","Model","Robust"),r"\midrule"]
for target,effects,label in [("z",["NULL","Z120","Z150"],"Between-donor coefficient"),("x",["NULL","X102","X105"],"Within-donor cell coefficient")]:
    lines.append(group_label(label,10))
    for n in [30,50,100,200]:
        for eff in effects:
            c=medium(n,eff)
            model,rob=[scientific("main",c,target,m) for m in [M,J]]
            for field in ["mean_est","sd_est","estimate_n"]:
                assert model[field]==rob[field]
            assert all(int(a[k])==1000 for k in ["estimate_n","ci_n","available"] for a in [model,rob])
            for a in (model,rob):
                if eff!="NULL":
                    assert a["matched_null_case"]==medium(n,"NULL")
            out += [model,rob]
            lines.append(row(n if eff=="NULL" else "",f"{rob['fold_change']:.2f}",num(rob["mean_est"]),num(rob["sd_est"]),num(model["se_sd"],2),num(rob["se_sd"],2),
                  pct(model["inclusion"]),pct(rob["inclusion"]),pct(model["rate"]),pct(rob["rate"])))
        if n<200: lines.append(r"\addlinespace[2pt]")
putcsv("data-s2a-estimation.csv",out)
body=r"""Independent, mean-one lognormal multipliers were added to a gamma baseline at both donor and cell levels ($\nu=1$, $1/\gamma=1$, added log-variance $\log(1.25)$ at each level). Each donor contributed about 400 cells. The generating coefficient is the natural logarithm of the fold change.
\par\small\renewcommand{\arraystretch}{1.08}
"""+table("rrrrrrrrrr",lines)+r"""
\note{Model-based and donor-robust Wald procedures use the same joint large-number (JLN) estimate. Coverage is the fraction of 95\% intervals containing the generating coefficient. Rejection uses the nominal $p<0.05$ cutoff. The fold-change 1 row gives the matched null for both alternatives. Each entry uses 1,000 valid datasets. The Monte Carlo SE for a percentage $100p$ is $100\sqrt{p(1-p)/1{,}000}$, approximately 0.69 percentage points near 5\% or 95\%. Data S2a gives exact counts and pointwise Wilson limits.}
"""
publish("table-s2-estimation","Table S2","Estimation, coverage and detection under hidden donor and cell variation",body)

# S5: precision from matched estimates, plus method-specific calibration and detection.
pfig=[]
for suffix in range(88,102):
    c=f"FOCUSED_{suffix:03}"
    target="z" if suffix<95 else "x"
    pair=paired["combined",c,target,P]
    for method in (J,P,"PGMM_WALD_MODEL",M):
        a=scientific("combined",c,target,method)
        a.update(paired_dispersion("combined",c,target,pair,P))
        null=scientific("combined",a["matched_null_case"],target,method)
        a["matched_null_rejected"]=null["rejected"]
        a["matched_null_valid_tests"]=null["available"]
        a["matched_null_rejection_wilson_lo"]=null["rejection_wilson_lo"]
        a["matched_null_rejection_wilson_hi"]=null["rejection_wilson_hi"]
        for k in ("paired_estimates","sd_ratio","sd_ratio_lo","sd_ratio_hi","paired_tails","difference","paired_mcse"):
            a["paired_JLN_robust_vs_PGMM_robust_"+k]=pair[k]
        a["fit_median_elapsed_seconds"]=timings["combined",c,a["workflow"]]["seconds"]
        a["fit_timed_calls"]=timings["combined",c,a["workflow"]]["measured"]
        pfig.append(a)
putcsv("data-s2b-precision.csv",pfig)
forest=[r"\begin{tikzpicture}[x=1cm,y=1cm,every node/.style={font=\small}]",r"\path[use as bounding box] (0,0) rectangle (16.2,3.9);"]
coord=lambda v:5.22+(float(v)-.89)/.13*6.50
forest.append(r"\draw[gray,densely dashed] ("+num(coord(1),3)+r",.6) -- ++(0,2.72);")
for suffix,lab,yy in [(88,"Donor, balanced cell counts",3.00),(89,"Donor, unequal cell counts",2.45),(95,r"Cell, weak dispersion ($1/\gamma=0.05$)",1.68),(98,r"Cell, strong dispersion ($1/\gamma=1$)",1.13)]:
    target="z" if suffix<95 else "x"
    rr=paired["combined",f"FOCUSED_{suffix:03}",target,P]
    x,low,hi=(coord(rr[k]) for k in ("sd_ratio","sd_ratio_lo","sd_ratio_hi"))
    forest+=[r"\node[anchor=west] at (0,"+str(yy)+") {"+lab+"};",
          rf"\draw[accent,line width=1.05pt] ({low:.4f},{yy}) -- ({hi:.4f},{yy});",
          rf"\draw[accent] ({low:.4f},{yy-.065}) -- ({low:.4f},{yy+.065});",
          rf"\draw[accent] ({hi:.4f},{yy-.065}) -- ({hi:.4f},{yy+.065});",
          rf"\filldraw[accent] ({x:.4f},{yy}) circle (2pt);",
          r"\node[anchor=west] at (11.9,"+str(yy)+r") {"+f"{float(rr['sd_ratio']):.4f} [{float(rr['sd_ratio_lo']):.4f}, {float(rr['sd_ratio_hi']):.4f}]"+r"};"]
forest.append(r"\node[anchor=west,font=\small\bfseries] at (11.9,3.58) {Ratio [95\% MC interval]};")
forest.append(r"\draw[black!65] (5.22,.62) -- (11.72,.62);")
for numtick in [.90,.92,.94,.96,.98,1.,1.02]:
    xx=coord(numtick);forest.append(rf"\draw[black!65] ({xx:.4f},.62) -- ++(0,-.09) node[below,font=\footnotesize] {{{numtick:.2f}}};")
forest.append(r"\end{tikzpicture}")
rates=[row(r"Cell dispersion","Fold",r"\multicolumn{2}{c}{Robust rejection}",r"\multicolumn{2}{c}{Robust interval coverage}"),r"\cmidrule(lr){3-4}\cmidrule(l){5-6}",row("","change","JLN","PGMM","JLN","PGMM"),r"\midrule"]
def fraction(r,numerator,denominator):
    k=int(r[numerator]);n=int(r[denominator]);return f"{k:,}/{n:,} ({100*k/n:.1f}" + r"\%)"
for label,ids in [(r"Weak ($1/\gamma=0.05$)",[95,96]),(r"Strong ($1/\gamma=1$)",[98,99])]:
    for idx,idnum in enumerate(ids):
        case=f"FOCUSED_{idnum:03}";jr,pr=[scientific("combined",case,"x",e) for e in (J,P)]
        rates.append(row(label if idx==0 else "",f"{jr['fold_change']:.2f}",*[fraction(r,"rejected","available") for r in (jr,pr)],*[fraction(r,"covered","ci_n") for r in (jr,pr)]))
    rates.append(r"\addlinespace[2pt]")
body=r"""The focused designs use 100 donors. In the donor-effect design, the two donor groups are balanced within each cell-count stratum. In the cell-effect design, the within-donor predictor is standardized and the offset varies with cell rank. Each null uses 4,000 datasets and each 1.02-fold alternative uses 1,500 separately generated datasets.
\panel{A\quad Empirical SD of JLN divided by empirical SD of PGMM}
"""+'\n'.join(forest)+r"""
\note{For each null, calculate the SD of the estimated log effect across the same 4,000 datasets separately for JLN and PGMM, then divide the JLN SD by the PGMM SD. A value below 1 favors JLN precision. The dashed line marks equal variability. Whiskers and brackets are 95\% Monte Carlo (MC) intervals using the paired log-SD-ratio standard error.}
\panel{B\quad Cell-effect rejection and coverage under weak and strong dispersion}
{\small\renewcommand{\arraystretch}{1.25}
"""+table("llrrrr",rates)+r"""}
\note{Both methods use donor-robust Wald inference. Detection uses the nominal $p<0.05$ cutoff and its matching fold-change 1 null. The weak and strong cell multipliers have mean one and variances 0.05 and 1. At the strong cell null, the empirical SDs were 0.00653 for JLN and 0.00706 for PGMM. JLN thus had 7.5\% smaller SD (95\% MC interval 6.4--8.5\% smaller). Both robust tests rejected close to 5\%. With model-based PGMM standard errors, 1,093/4,000 (27.3\%) null tests rejected.}
\note{Data S2b gives the valid estimate, interval and test counts, pointwise Wilson limits, paired precision intervals and ordinary-fit times across the focused donor-size and cell-dispersion designs. At the strong cell null the median times to fit the simulated gene were 23.01 seconds for JLN and 4.28 seconds for PGMM across 4,000 calls each.}
"""
publish("figure-s5-precision","Figure S5","Precision of JLN and PGMM for donor and cell effects",body)

# S3: direct DEVIL comparison using common inputs; preserve positive and adverse contrasts.
vrows=[]
for nn in (30,50,100,200):
    for target,effects in [("z",["NULL","Z150"]),("x",["NULL","X102"])]:
        for e in effects:vrows.append(("main",medium(nn,e),target,nn,"Hidden, medium"))
for idnum,lab in [(88,"Balanced counts"),(89,"Unequal counts"),(91,"Unequal counts"),(92,"Low donor variation")]:
    vrows.append(("combined",f"FOCUSED_{idnum:03}","z",100,lab))
rows=[];panel1=[];panel2=[]
for g,c,target,nn,setting in vrows:
    pair=paired[g,c,target,V];both,jonly,vonly,nnvalid=(int(pair[k]) for k in ["both_reject","only_JLN_reject","only_other_reject","paired_tails"])
    rej=[(both+jonly,nnvalid),(both+vonly,nnvalid)]
    for j,m in enumerate((J,V)):
        r=scientific(g,c,target,m);r["design_label"]=setting
        r.update(paired_dispersion(g,c,target,pair,V))
        null_pair = paired[g,r["matched_null_case"],target,V]
        null_count = int(null_pair["paired_tails"])
        null_rejected = int(null_pair["both_reject"])+int(null_pair["only_JLN_reject" if j==0 else "only_other_reject"])
        r["matched_null_paired_rejected"] = null_rejected
        r["matched_null_paired_valid_tests"] = null_count
        r["matched_null_paired_wilson_lo"],r["matched_null_paired_wilson_hi"] = wilson(null_rejected,null_count)
        r.update({"paired_rejections":rej[j][0],"paired_valid":nnvalid,"paired_rejection_wilson_lo":wilson(*rej[j])[0],"paired_rejection_wilson_hi":wilson(*rej[j])[1]})
        for k,v in pair.items():
            if k not in ("case","target","group","method_route"):r["pair_"+k]=v
        rows.append(r)
    j,v=rej;fc=rows[-1]["fold_change"]
    jrate,vRate=[f"{k:,} ({100*k/n:.1f}" + r"\%)" for k,n in (j,v)]
    targetname="Donor" if target=="z" else "Cell"
    dat=row(str(nn) if g=="main" else setting,targetname if g=="main" else f"{nn}",f"{fc:.2f}",f"{nnvalid:,}",jrate,vRate,
        f"{float(pair['sd_ratio']):.3f} [{float(pair['sd_ratio_lo']):.3f}, {float(pair['sd_ratio_hi']):.3f}]")
    if g!="main" or nn in (30,200):
        (panel1 if g=="main" else panel2).append(dat)
putcsv("data-s2c-devil.csv",rows)
def deviltable(is_main,rows):
    heads=["Donors","Target"] if is_main else ["Cell counts","Donors"]
    return table("llrrrrr",[row(*heads,"Fold","Paired",r"\multicolumn{2}{c}{Rejections, count (\%)}",r"Paired SD ratio"),
           r"\cmidrule(lr){5-6}",row("","","change","tests","JLN","DEVIL",r"JLN/DEVIL [95\% MC]"),r"\midrule",*rows])
body=r"""sc-RoPE uses joint large-number (JLN) estimation and a donor-robust Wald test. DEVIL fits a marginal negative-binomial regression to cells with donor-clustered uncertainty. Its archived native implementation reports the larger of the clustered and unclustered $p$-values. Both methods estimate the same prespecified gene--predictor contrast in each paired dataset. The SD ratio divides the empirical SD of the JLN coefficients by that of DEVIL across those datasets. A ratio below 1 indicates smaller sampling variability for JLN. A ratio above 1 indicates smaller sampling variability for DEVIL.
\panel{A\quad Hidden donor and cell variation}
{\small\renewcommand{\arraystretch}{1.22}
"""+deviltable(True,panel1)+r"""}
\note{Fold change 1 gives the matched null. At 200 donors, DEVIL was conservative for the cell null (3.2\%, 95\% Wilson interval 2.3--4.5\%). JLN rejected 5.0\% (3.8--6.5\%). The paired cell coefficient SDs were 0.00632 and 0.01014 for JLN and DEVIL, respectively. The lower DEVIL detection rate at a 1.02-fold cell effect therefore accompanies both greater variability and lower null rejection. For the donor null, both methods were near 5\% at 200 donors and above 10\% at 30. Panel A uses the medium-variation design in Table S2.}
\panel{B\quad Between-donor effect with balanced or unequal cell counts}
{\small\renewcommand{\arraystretch}{1.22}
"""+deviltable(False,panel2)+r"""}
\note{In this separate design, 100 donors contribute 40,000 cells. Balanced donors contribute 400 cells each. In the unequal condition, groups are balanced within strata of 40, 160, 400 or 1,000 cells per donor. JLN had 24.7\% smaller SD in the unequal-count null (95\% Monte Carlo interval 23.1--26.2\% smaller). The low-donor-variation control uses balanced counts. Each null has 4,000 planned datasets and the 1.5-fold alternative has 1,500.}
\note{Counts use $p<0.05$ on datasets with two valid tests. Brackets give 95\% Monte Carlo (MC) intervals for each paired SD ratio. Data S2c provides method-specific and paired counts, the two empirical SDs, and the matched null for each alternative, including the 50- and 100-donor results for Panel A.}
"""
publish("table-s3-devil","Table S3","Direct comparison of donor-robust JLN and DEVIL",body)

# S4: preserve discordance (and agreement) counts and paired MC uncertainty.
out=[];panels=[]
for family,label in [("GAMMA","Gamma donor effects"),("LOGNORMAL","Lognormal donor effects")]:
    rows=[row("Donors","Comparator","Pairs","Both","JLN","Comp.","Neither",r"$\Delta$ (pp)","MCSE (pp)"),row("","","","reject","only","only","rejects","",""),r"\midrule"]
    for n in [30,50,100,200]:
        case=f"FIN26_{family}_REF_N{n:03}_NULL"
        for route,short in [(N,"NEBULA-LN"),(E,"edgeR")]:
            rr=dict(paired["reference",case,"z",route]); count=int(rr["paired_tails"]);a,j,c=(int(rr[k]) for k in ["both_reject","only_JLN_reject","only_other_reject"])
            rr["neither_reject"]=count-a-j-c
            for name,m in [("JLN",J),("comparator",route)]:
                reg=summary["reference",case,"z",m]
                rr[name+"_method_specific_valid"]=reg["available"]
                rr[name+"_method_specific_rejected"]=reg["rejected"]
            out.append(rr)
            rows.append(row(n if route==N else "",short,f"{count:,}",a,j,c,rr["neither_reject"],f"{100*float(rr['difference']):+.1f}",f"{100*float(rr['paired_mcse']):.2f}"))
        if n<200:rows.append(r"\addlinespace[3pt]")
    panels.append(r"\panel{"+label+"}\n"+table("rlrrrrrrr",rows))
putcsv("data-s2d-disagreement.csv",out)
body=r"""For each donor effect distribution and donor count, the donor-robust JLN test and its comparator used the same simulated gene, cells and donors within each pair. Entries count donor null tests rejecting at the nominal $p<0.05$ threshold. Each planned design contains 1,000 datasets.
\par\small\renewcommand{\arraystretch}{1.17}
"""+'\n'.join(panels)+r"""
\note{The gamma donor multiplier matches the mean and variance of $\exp(U)$ with $U\sim N(0,\nu)$, and $\nu=1$ in both designs. The cell multiplier has mean one and variance $1/\gamma=1$. Native NEBULA-LN uses model-based Wald inference and edgeR uses its donor-pseudobulk quasi-likelihood test.}
\note{Each row is a separate comparison restricted to authenticated shared inputs with two valid tests. $\Delta$ is the JLN rejection percentage minus the comparator percentage in that row. Its Monte Carlo SE (MCSE) uses the standard deviation of the within-input indicator difference divided by the square root of the paired sample size. Both are in percentage points (pp). Data S2d also lists the original method-specific rejection and valid-test counts.}
"""
publish("table-s4-disagreement","Table S4","Paired donor-test decisions in the reference designs",body)
print("Wrote the estimation, precision, DEVIL and paired-decision summaries for Figure S5 and Tables S2–S5.")
