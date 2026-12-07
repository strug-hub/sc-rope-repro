"""Build supplementary calibration figures and their exact source table without running fits.

Usage: python build_calibration.py [--integration PATH] [--project PATH]
Requires reportlab. Set SCROPE_FONT_DIR if Arial TrueType fonts live elsewhere.
"""
import argparse
import csv
import gzip
import math
import os
import re
from pathlib import Path
from statistics import NormalDist

from reportlab.lib.colors import HexColor, white
from reportlab.lib.pagesizes import letter
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description="Build calibration data and the intermediate ReportLab proofs.")
parser.add_argument("--out", type=Path, required=True)
OUT = parser.parse_args().out
OUT.mkdir(parents=True, exist_ok=True)
tables = ROOT / "data/integrated/tables"
hist = ROOT / "data/design"

J = "JLN_WALD_ROBUST"
M = "JLN_WALD_MODEL"
N = "NEBULA_LN_MODEL_WALD"
P = "PGMM_WALD_ROBUST"
H = "HL_WALD_ROBUST"
NH = "NEBULA_HL_MODEL_WALD"
E = "EDGER_NATIVE_ROBUST_QL_F"
PM = "PGMM_WALD_MODEL"
HM = "HL_WALD_MODEL"
style = {
    J: ("Robust JLN", "#00786E", "circle", [], True),
    M: ("Model-based JLN", "#925122", "square", [4, 2], False),
    N: ("NEBULA-LN", "#2B4562", "square", [4, 2], False),
    P: ("Robust PGMM", "#785188", "diamond", [1.5, 2.5], True),
    H: ("Corrected HL, robust", "#A15827", "triangle", [4, 2], False),
    NH: ("Native NEBULA-HL", "#2B4562", "square", [1.5, 2], False),
    E: ("edgeR pseudobulk", "#96572C", "triangle", [5, 2, 1, 2], False),
    PM: ("Model-based PGMM", "#60606E", "diamond", [], False),
    HM: ("Corrected HL, model-based", "#87400C", "triangle", [], False),
}
ink = HexColor("#213A3B")
muted = HexColor("#536867")
line_col = HexColor("#D7E0DF")
accent = HexColor("#00665D")
fontdir = Path(os.environ.get("SCROPE_FONT_DIR", "/System/Library/Fonts/Supplemental"))
names = ("Arial.ttf", "Arial Bold.ttf", "Georgia.ttf")
if not (fontdir / names[0]).is_file() and "SCROPE_FONT_DIR" not in os.environ:
    fontdir = Path("/usr/share/fonts/truetype/liberation2")
    names = ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSerif-Regular.ttf")
for tag, name in zip(("SuppRegular", "SuppBold", "SuppSerif"), names):
    pdfmetrics.registerFont(TTFont(tag, str(fontdir / name)))
normal, bold = "SuppRegular", "SuppBold"

def csvrows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        return list(csv.DictReader(f))

authority = csvrows(tables / "scientific_case_summaries.csv.gz")
keyed = {(r["group"], r["case"], r["method_route"], r["target"]): r for r in authority}
assert len(keyed) == len(authority)
panels = csvrows(tables / "candidate_scientific_results.csv")
design = {}
for source in ["main", "extension", "scope"]:
    design.update({r["case_id"]:r for r in csvrows(hist / source / "CASE_DESIGN.csv")})
evidence = {}

def wilson(k, n):
    if not n:
        return None, None
    z = NormalDist().inv_cdf(.975)
    p = k / n
    d = 1 + z*z/n
    mid = (p + z*z/(2*n))/d
    radius = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))/d
    return max(0,mid-radius), min(1,mid+radius)

def assign(group, case, method, target, figure, source, mark="", pilot=False):
    key = group,case,method,target
    r = keyed[key]
    available, rejected = int(r["available"]),int(r["rejected"])
    assert rejected <= available <= int(r["planned_calls"])
    if key not in evidence:
        cd = design.get(case, {})
        n = int(re.search(r"_N(\d+)_NULL$", case)[1])
        l,u = wilson(rejected, available)
        evidence[key] = {
            "figures":set(), "drawn_panels":set(), "integration_panels_or_table":set(),
            "source_group":group, "case_id":case, "donors":n,
            "target":"cell slope x" if target=="x" else "donor slope z",
            "target_coordinate":target, "method":style[method][0], "method_route":method,
            "source_role":"retained external" if method in [N,NH,E] else "refreshed sc-RoPE",
            "recorded_version":r["versions"], "evidence_kind":"pilot only" if pilot else "scientific null",
            "family":cd.get("family") or ("LOGNORMAL" if "LOGNORMAL" in case else "GAMMA"),
            "mechanism":cd.get("mechanism") or "reference", "centering":cd.get("centering",""),
            "scenario":cd.get("scenario",""), "donor_nu":cd.get("v_match","") if "REF_" not in case else "1",
            "cell_multiplier_variance_1_over_gamma":cd.get("phi",cd.get("cell_variance","")) if "REF_" not in case else "1",
            "scope_mean_one_donor_multiplier_variance":cd.get("donor_variance",""),
            "added_donor_log_variance":cd.get("tau_d2",""), "added_cell_log_variance":cd.get("tau_c2",""),
            "planned_calls":int(r["planned_calls"]), "observed_rows":int(r["observed_rows"]),
            "valid_tests":available,"reject_p_lt_0p05":rejected, "rejection_probability":rejected/available if available else "",
            "wilson_95_low":l,"wilson_95_high":u,"mc_standard_error":r["mcse"],
            "n_estimates":r["estimate_n"],"empirical_sd":r["sd_est"],"n_standard_errors":r["se_n"],
            "mean_se_over_empirical_sd":r["se_sd"],
        }
    x=evidence[key]
    x["figures"].add(figure);x["integration_panels_or_table"].add(source)
    if mark: x["drawn_panels"].add(mark)
    return x

# Load the declared supplementary grids. The authority table also supplies measured
# methods outside a gallery panel, such as PGMM at the middle hidden severity.
for r in panels:
    p = r["panel"]
    spec = None
    if p=="SIM-REFERENCE-P01" or p in ("SIM-DISPERSION-GRID-P01","SIM-DISPERSION-GRID-P02"):
        spec=("S1",{J,M,N})
    if p in ("SIM-HIDDEN-P01","SIM-HIDDEN-P02","SIM-HIDDEN-P03","SIM-HIDDEN-P04","SIM-HIDDEN-P07","SIM-HIDDEN-P08"):
        spec=("S2",{J,M,N,E})
    if p in ("SIM-HIDDEN-P05","SIM-HIDDEN-P06"):
        spec=("S2",{J,M,N,E,P,PM})
    if spec and r["method_route"] in spec[1]:
        x=assign(r["group"],r["case"],r["method_route"],r["target"],spec[0],p)
        assert x["reject_p_lt_0p05"]==int(r["rejected"]) and x["valid_tests"]==int(r["available"])
        assert abs(x["wilson_95_low"]-float(r["lo"]))<1e-11 and abs(x["wilson_95_high"]-float(r["hi"]))<1e-11

for key,r in keyed.items():
    group,case,method,target=key
    if not case.endswith("_NULL"):continue
    if re.match("EXT26_GAMMA_BOTH_MIDDLE_(MP|NMP)_",case) and method in (P,PM):
        assign(*key,"S2","scientific_case_summaries")
    is_reference=group=="reference" and re.match("FIN26_(GAMMA|LOGNORMAL)_REF_",case)
    is_hidden=re.match("EXT26_(NEXT_GAMMA_BOTH_MEDIUM|GAMMA_BOTH_MIDDLE)_(MP|NMP)_",case)
    if (is_reference or is_hidden) and method in (J,H,HM,NH):
        pilot=int(r["planned_calls"])<10
        assign(*key,"S3","scientific_case_summaries",pilot=pilot)

def find(group,case,method,target,panel):
    key=group,case,method,target
    if key not in evidence: return None
    row=evidence[key];row["drawn_panels"].add(panel)
    return row

# Vector page grammar. Coordinates are measured in points from the upper left.
W, HT = letter
def txt(c,x,y,t,size=10,font=normal,col=ink,align="left"):
    c.setFillColor(col);c.setFont(font,size)
    {"left":c.drawString,"center":c.drawCentredString,"right":c.drawRightString}[align](x,HT-y,str(t))

def rule(c,x,y,x2,y2,color=line_col,width=.6,dash=()):
    c.saveState();c.setStrokeColor(color);c.setLineWidth(width);c.setDash(list(dash))
    c.line(x,HT-y,x2,HT-y2);c.restoreState()

def wrapped(c,x,y,text,width,size=9.6,leading=13.0):
    for ln in simpleSplit(text,normal,size,width):
        txt(c,x,y,ln,size);y+=leading
    return y

def marker(c,x,y,method,size=3.1):
    _,hexcode,form,_,fill=style[method];color=HexColor(hexcode)
    c.saveState();c.setStrokeColor(color);c.setFillColor(color if fill else white);c.setLineWidth(1.2)
    yy=HT-y
    if form=="circle": c.circle(x,yy,size,stroke=1,fill=1)
    elif form=="square": c.rect(x-size,yy-size,2*size,2*size,stroke=1,fill=1)
    else:
        d=size*1.22
        pts=[(x,yy+d),(x+d,yy),(x,yy-d),(x-d,yy)] if form=="diamond" else [(x,yy+d),(x+d,yy-d*.75),(x-d,yy-d*.75)]
        path=c.beginPath();path.moveTo(*pts[0])
        for pt in pts[1:]:path.lineTo(*pt)
        path.close();c.drawPath(path,stroke=1,fill=1)
    c.restoreState()

def legend(c,x,y,methods,size=8.7):
    for method in methods:
        name,color,shape,dash,fill=style[method]
        rule(c,x,y-2,x+16,y-2,HexColor(color),1.25,dash);marker(c,x+8,y-2,method,2.8)
        txt(c,x+21,y+.8,name,size)
        x+=21+pdfmetrics.stringWidth(name,normal,size)+20

def header(c,label,title):
    rule(c,34,31,W-34,31,accent,2)
    txt(c,34,51,label,10,bold,accent)
    txt(c,34,80,title,20,"SuppSerif")

def label(c,x,y,text):
    txt(c,x,y,text,10.5,bold)

def foot(c,y,cap):
    rule(c,34,y,W-34,y)
    return wrapped(c,34,y+17,cap,W-68)

def chart(c,left,top,width,height,series,xs,xlabels,ylims,ticks,ref=5,metric="rate",connect=False):
    pad_l,pad_r=27,10
    l,r=left+pad_l,left+width-pad_r
    t,b=top+6,top+height-18
    lo,hi=ylims
    def X(x):return l+10+(r-l-20)*(x-min(xs))/(max(xs)-min(xs))
    def Y(y):return b-(y-lo)*(b-t)/(hi-lo)
    for val in ticks:
        yy=Y(val)
        if abs(val-ref)>1e-9:rule(c,l,yy,r,yy)
        txt(c,l-5,yy+3,f"{val:g}",8.3,col=muted,align="right")
    rule(c,l,Y(ref),r,Y(ref),HexColor("#475D5A"),.95,[3,2])
    for val,n in zip(xs,xlabels):
        rule(c,X(val),b,X(val),b+3,muted,.65)
        txt(c,X(val),b+14,n,8.6,col=ink,align="center")
    sorted_series=list(series.items()); delta=5.6 if len(sorted_series)>1 else 0
    for idx,(method,points) in enumerate(sorted_series):
        color=HexColor(style[method][1]); pos=[]
        for x,row in zip(xs,points):
            if row is None:continue
            xx=X(x)+(idx-(len(sorted_series)-1)/2)*delta
            if metric=="ratio":
                val=float(row["mean_se_over_empirical_sd"])
            else:
                val=100*row["rejection_probability"]
                low=100*row["wilson_95_low"];high=100*row["wilson_95_high"]
                assert low>=lo-1e-7 and high<=hi+1e-7,(row["case_id"],low,high,ylims)
                rule(c,xx,Y(low),xx,Y(high),color,.8)
                rule(c,xx-1.8,Y(low),xx+1.8,Y(low),color,.8)
                rule(c,xx-1.8,Y(high),xx+1.8,Y(high),color,.8)
            assert lo<=val<=hi
            pos.append((xx,Y(val)))
        if connect:
            for u,v in zip(pos[:-1],pos[1:]):rule(c,*u,*v,color,1.05,style[method][3])
        for xx,yy in pos:marker(c,xx,yy,method)

def drawpanel(c,fig,let,col,y,ttl,ids,group,targ,methods,xs,xlabels,ylims,ticks,**kw):
    l=[34,315][col]; w=263
    label(c,l,y,let+"   "+ttl)
    series={m:[find(group,k,m,targ,fig+let) for k in ids] for m in methods}
    chart(c,l,y+7,w,112,series,xs,xlabels,ylims,ticks,**kw)

def refcase(fam,n):return f"FIN26_{fam}_REF_N{n:03d}_NULL"
def gridcase(fam,v,phi):return f"EXT26_DISP_{fam}_V{v}_PHI{phi}_N200_NULL"
def hidcase(mech,sev,cen,n):
    block="EXT26_NEXT_GAMMA" if sev in ["MILD","MEDIUM"] else "EXT26_GAMMA"
    return f"{block}_{mech}_{sev}_{cen}_N{n:03d}_NULL"
def group_for(sev):return "main" if sev in ["MILD","MEDIUM"] else "extension"
ns=[30,50,100,200]; grid=[("0p1","0p1"),("0p1","1"),("1","0p1"),("1","1")]; gl=["0.1, 0.1","0.1, 1","1, 0.1","1, 1"]
def maincanvas(name,title):
    c=canvas.Canvas(str(OUT/name),pagesize=letter,pageCompression=1)
    c.setTitle(title);c.setAuthor("sc-RoPE simulation supplement");return c

cap1=("A–B show rejection of a null cell coefficient across donor counts at ν = 1 and 1/γ = 1. C–D vary donor log-variance ν and cell-multiplier variance 1/γ at 200 donors. The gamma multiplier is matched to the first two moments of the lognormal donor multiplier. E–F use the donor coefficient and compare the mean standard error with the empirical SD of estimates on the same JLN fits. A ratio of one is the calibration target. At ν = 1 and 1/γ = 0.1 in F, model-based and robust ratios are 0.73 and 0.96. Points in A–D are percentages of valid tests rejecting at 0.05. Whiskers are pointwise 95% Wilson Monte Carlo intervals. Dashed lines mark 5% or a ratio of one. Data S1 gives the exact denominators. PGMM was outside the reference grid allocation.")
c=maincanvas("Figure-S1-reference-calibration.pdf","Figure S1. Reference calibration and standard errors")
header(c,"Figure S1","Reference calibration and standard errors")
txt(c,34,105,"Cell-effect null rejection (%)",11,bold)
legend(c,288,105,[J,N])
for j,fam in enumerate(["GAMMA","LOGNORMAL"]):
    drawpanel(c,"S1","AB"[j],j,131,fam.title()+" donors", [refcase(fam,n) for n in ns],"reference","x",[J,N],ns,ns,(0,12),[0,5,10],connect=True)
txt(c,306,272,"Number of independent donors",9,align="center")
txt(c,34,305,"Cell-effect null rejection at 200 donors (%)",11,bold)
for j,fam in enumerate(["GAMMA","LOGNORMAL"]):
    drawpanel(c,"S1","CD"[j],j,330,fam.title()+" donors",[gridcase(fam,*p) for p in grid],"extension","x",[J,N],range(4),gl,(0,10),[0,5,10])
txt(c,306,471,"Donor and cell dispersion (ν, 1/γ)",9,align="center")
txt(c,34,504,"Donor-effect SE / empirical SD",11,bold)
legend(c,281,504,[M,J])
for j,fam in enumerate(["GAMMA","LOGNORMAL"]):
    drawpanel(c,"S1","EF"[j],j,529,fam.title()+" donors",[gridcase(fam,*p) for p in grid],"extension","z",[M,J],range(4),gl,(.65,1.1),[.7,.8,.9,1,1.1],ref=1,metric="ratio")
txt(c,306,670,"Donor and cell dispersion (ν, 1/γ)",9,align="center")
assert foot(c,684,cap1)<797
c.save()

cap2=("A–D show hidden donor variation alone, hidden cell variation alone or both at 200 donors. The active log-multiplier variance is log(1.25). Centering each independent multiplier at mean one preserves the marginal mean given the design. Without centering, the mean count increases by a constant factor at these settings. E–F increase the log variances of both mean-one multipliers together. At variance 2 the robust donor test still rejects 108/1,000 nulls. Percentages use valid method-specific tests. Whiskers are pointwise 95% Wilson Monte Carlo intervals and dashed lines mark 5%. PGMM appears at measured settings. edgeR donor pseudobulk tests the donor contrast. Data S1 extends the comparisons to 30, 50 and 100 donors.")
c=maincanvas("Figure-S2-hidden-sensitivity.pdf","Figure S2. Source, centering and size of hidden effects")
header(c,"Figure S2","Source, centering and size of hidden effects")
legend(c,35,106,[J,N,P,E])
for i,cen in enumerate(["MP","NMP"]):
    y=139+180*i
    txt(c,34,y,["Mean-one hidden multipliers","Uncentered hidden multipliers"][i],11,bold)
    for j,tgt in enumerate(["x","z"]):
        ids=[hidcase(m,"MEDIUM",cen,200) for m in ["DONOR","CELL","BOTH"]]
        methods=[J,N,P] if tgt=="x" else [J,N,P,E]
        drawpanel(c,"S2","ABCD"[2*i+j],j,y+26,["Cell null rejection (%)","Donor null rejection (%)"][j],ids,"main",tgt,methods,[1,2,3],["Donor only","Cell only","Both"],(0,15),[0,5,10,15])
y=499;txt(c,34,y,"Increasing hidden variation at both levels",11,bold)
for j,tgt in enumerate(["x","z"]):
    panel_id="EF"[j];left=[34,315][j]
    label(c,left,y+26,panel_id+"   "+["Cell null rejection (%)","Donor null rejection (%)"][j])
    methods=[J,N,P] if tgt=="x" else [J,N,P,E]
    sevlist=["MILD","MEDIUM","MIDDLE","STRONG"]
    series={m:[find(group_for(sev),hidcase("BOTH",sev,"MP",200),m,tgt,"S2"+panel_id) for sev in sevlist] for m in methods}
    chart(c,left,y+33,263,112,series,[1,2,3,4],["log(1.1)","log(1.25)","log(2)","2"],(0,40),[0,5,10,20,30,40])
txt(c,306,663,"Added log-multiplier variance at each level",9,align="center")
assert foot(c,682,cap2)<797
c.save()

cap3=("A–B use lognormal donor multipliers at ν = 1 and 1/γ = 1. The HL workflows were measured at 30, 100 and 200 donors in this reference design. At 200 donors robust JLN and corrected HL agreed on all 997 common valid donor decisions, with 67 rejections each. C–F add independent, mean-one donor and cell multipliers to a gamma baseline. Each added log variance is log(1.25) in C–D and log(2) in E–F. Colored shapes identify robust JLN, robust corrected HL and the native NEBULA-HL model-based Wald test. Whiskers show pointwise 95% Wilson intervals around rejection among valid tests. The dashed line marks 5%. Gamma-reference HL allocations of only 1–2 fits are flagged as pilots in Data S1.")
c=maincanvas("Figure-S3-HL-comparison.pdf","Figure S3. Calibration of corrected HL and JLN")
header(c,"Figure S3","Calibration of corrected HL and JLN")
legend(c,34,105,[J,H,NH])
for i in range(3):
    y=139+179*i
    txt(c,34,y,["Lognormal donor reference","Mean-one hidden effects at both levels, log variance log(1.25)","Mean-one hidden effects at both levels, log variance log(2)"][i],11,bold)
    nlist=[30,100,200] if i==0 else ns
    group=["reference","main","extension"][i]
    ids=[refcase("LOGNORMAL",n) if i==0 else hidcase("BOTH",["","MEDIUM","MIDDLE"][i],"MP",n) for n in nlist]
    for j,tgt in enumerate(["x","z"]):
        drawpanel(c,"S3","ABCDEF"[2*i+j],j,y+25,["Cell null rejection (%)","Donor null rejection (%)"][j],ids,group,tgt,[J,H,NH],nlist,nlist,(0,20),[0,5,10,15,20],connect=True)
txt(c,306,662,"Number of independent donors",9,align="center")
assert foot(c,682,cap3)<797
c.save()

fields=list(next(iter(evidence.values())))
with (OUT/"Data-S1-calibration.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
    for k,r in sorted(evidence.items(),key=lambda kv:(min(kv[1]["figures"]),kv[0])):
        row={a:"; ".join(sorted(v)) if isinstance(v,set) else v for a,v in r.items()}
        w.writerow(row)
