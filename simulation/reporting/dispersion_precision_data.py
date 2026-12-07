"""Numerical TikZ artwork builders from the supplementary dispersion and precision analysis."""
import argparse
import csv
from pathlib import Path


def read_rows(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


PREAMBLE = r"""% Plot geometry for the dispersion and precision comparisons.
\documentclass[tikz,border=0pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{tgheros,amsmath}
\renewcommand{\familydefault}{\sfdefault}
\definecolor{ink}{HTML}{20343B}
\definecolor{muted}{HTML}{47595F}
\definecolor{teal}{HTML}{006F65}
\definecolor{navy}{HTML}{334657}
\definecolor{plum}{HTML}{624977}
\definecolor{axis}{HTML}{9BA9AA}
\definecolor{light}{HTML}{D6DEDD}
\definecolor{mint}{HTML}{ECF5F2}
\newcommand{\fsmall}{\sffamily\fontsize{7.6}{9.1}\selectfont}
\newcommand{\fnormal}{\sffamily\fontsize{8.25}{9.9}\selectfont}
\newcommand{\fhead}{\sffamily\bfseries\fontsize{10}{12}\selectfont}
\begin{document}
\begin{tikzpicture}[x=1mm,y=-1mm,every node/.style={inner sep=0pt,outer sep=0pt,text=ink,font=\fnormal}]
"""
POSTAMBLE = r"\end{tikzpicture}"+"\n"+r"\end{document}"+"\n"


def node(x, y, content, style="", anchor="west"):
    options = f"anchor={anchor}" + ("," + style if style else "")
    return rf"\node[{options}] at ({x:.4f},{y:.3f}) {{{content}}};"


def line(x1, y1, x2, y2, style):
    return rf"\draw[{style}] ({x1:.4f},{y1:.3f}) -- ({x2:.4f},{y2:.3f});"


def rectangle(x1, y1, x2, y2, colour):
    return rf"\fill[{colour}] ({x1:.4f},{y1:.3f}) rectangle ({x2:.4f},{y2:.3f});"


def panel(y, letter, title):
    return [
        node(0.4,y,letter,r"text=teal,font=\fhead"),
        node(6.6,y,title,r"font=\fhead"),
        line(0.4,y+2.85,5.0,y+2.85,"teal,line width=0.9pt"),
        line(6.6,y+2.85,135.6,y+2.85,"light,line width=0.45pt"),
    ]


def dot(x, y, method):
    if method=="model":
        return rf"\draw[teal,fill=white,line width=0.70pt] ({x-0.56:.4f},{y-0.56:.3f}) rectangle ({x+0.56:.4f},{y+0.56:.3f});"
    return rf"\fill[teal] ({x:.4f},{y:.3f}) circle[radius=0.70mm];"


def s4(data):
    """Use the rates and Wilson bounds for the 36 displayed tests."""
    cases = {(r["scenario"],r["target"],int(r["donors"]),r["test"]):r for r in data
             if r["shown_in_figure_s4"]=="1"}
    art = [r"\path[use as bounding box] (0,0) rectangle (136,107);"]
    art += [
        node(0.4,2.2,"Same JLN fit",r"font=\fnormal\bfseries"),
        line(24.0,2.2,29.5,2.2,"teal,line width=0.6pt"),dot(26.75,2.2,"model"),
        node(31.0,2.2,"Model-based SE",r"font=\fsmall"),
        line(56.5,2.2,62.0,2.2,"teal,line width=0.7pt"),dot(59.25,2.2,"robust"),
        node(63.5,2.2,"Donor-robust SE",r"font=\fsmall"),
        line(106.0,2.2,111.5,2.2,"navy,dash pattern=on 2pt off 1.5pt,line width=0.6pt"),
        node(113,2.2,r"5\% nominal",r"font=\fsmall,text=muted"),
    ]
    drew=0
    for target,level,letter,title,top in [("z","DONOR","(a)","Between-donor contrast under varying donor dispersion",10),
                                          ("x","CELL","(b)","Within-donor contrast under varying cell dispersion",55.5)]:
        art += panel(top,letter,title)
        profiles=[("BASELINE","Constant variance"),
                  (level+"_INDEPENDENT",rf"Independent of \({target}\)"),
                  (level+"_MAGNITUDE",rf"Increases with \(\lvert {target}\rvert\)"),
                  (level+"_DIRECTIONAL",rf"Increases with \({target}\)")]
        if target=="x":profiles.append(("EXTRA_NB_NOISE","Extra NB noise (size 1)"))
        ys=[top+13+6.0*i for i in range(len(profiles))]
        ybase=ys[-1]+3.55
        art.append(node(0.55,top+6.9,"Dispersion profile",r"font=\fsmall\bfseries,text=muted"))
        for (_,label),y in zip(profiles,ys):art.append(node(0.6,y,label))
        for n,x0 in [(30,34.2),(200,87.4)]:
            def x(rate):
                return x0+rate/0.12*47.8
            art.append(node(x(.06),top+6.9,f"{n} donors",r"font=\fnormal\bfseries",anchor="center"))
            art.append(line(x(.05),ys[0]-3.1,x(.05),ybase,
                            "navy,dash pattern=on 2pt off 1.5pt,line width=0.55pt"))
            art.append(line(x0,ybase,x(.12),ybase,"axis,line width=0.45pt"))
            for tick in [0,5,10]:
                art.append(line(x(tick/100),ybase,x(tick/100),ybase+0.75,"axis,line width=0.45pt"))
                art.append(node(x(tick/100),ybase+3,rf"{tick}\%",r"font=\fsmall,text=muted",anchor="center"))
            for (scenario,_),y in zip(profiles,ys):
                model=cases[(scenario,target,n,"JLN_WALD_MODEL")]
                robust=cases[(scenario,target,n,"JLN_WALD_ROBUST")]
                art.append(line(x(float(model["rejection_fraction"])),y-0.99,
                                x(float(robust["rejection_fraction"])),y+0.99,
                                "axis,line width=0.5pt"))
                for kind,dy in [("model",-0.99),("robust",0.99)]:
                    row=cases[(scenario,target,n,"JLN_WALD_"+kind.upper())]
                    assert int(row["valid"])==2000
                    lo,p,hi=[float(row[k]) for k in ["wilson95_lower","rejection_fraction","wilson95_upper"]]
                    assert lo<=p<=hi and abs(p-int(row["rejected_at_0.05"])/2000)<1e-8
                    ypos=y+dy
                    art.append(line(x(lo),ypos,x(hi),ypos,"teal,line width=0.60pt"))
                    for val in [lo,hi]:art.append(line(x(val),ypos-0.35,x(val),ypos+0.35,"teal,line width=0.45pt"))
                    art.append(dot(x(p),ypos,kind))
                    drew+=1
        if target=="x":
            art.append(node(84.6,ybase+7.0,r"Null rejection (\%)",r"font=\fsmall\bfseries,text=muted",anchor="center"))
    assert drew==36
    return PREAMBLE+"\n".join(art)+"\n"+POSTAMBLE


def s5(data):
    """Plot matched null SD ratios and the original four cell-effect rows."""
    cases={(r["case"],r["method_route"]):r for r in data}
    sd_prefix="paired_JLN_robust_vs_PGMM_robust_sd_ratio"
    art=[r"\path[use as bounding box] (0,0) rectangle (136,107.0);"]
    art+=panel(2.5,"(a)","Precision of the fitted coefficient")
    art += [
        node(0.65,10,"Effect and design",r"font=\fsmall\bfseries,text=muted"),
        node(103,10,"SD ratio",r"font=\fsmall\bfseries,text=muted",anchor="east"),
        node(135.4,10,r"95\% MC interval",r"font=\fsmall\bfseries,text=muted",anchor="east"),
        node(0.65,15.0,"Between donors",r"font=\fnormal\bfseries"),
        node(0.65,32.2,"Within donors",r"font=\fnormal\bfseries"),
        rectangle(0.2,41.8,135.8,47.6,"mint"),
    ]
    def x(ratio):
        return 41.1+(ratio-.90)/.12*48.9
    art.append(node(x(1),10,"Equal SDs",r"font=\fsmall\bfseries,text=muted",anchor="center"))
    art.append(line(x(1),12.5,x(1),49.4,"navy,dash pattern=on 2pt off 1.5pt,line width=0.60pt"))
    for case,label,y in [(88,"Equal cell counts",20.5),(89,"Unequal cell counts",26.2),
                         (95,r"Weak dispersion \((0.05)\)",38.0),(98,r"Strong dispersion \((1)\)",44.6)]:
        r=cases[(f"FOCUSED_{case:03d}","JLN_WALD_ROBUST")]
        p,lo,hi=[float(r[sd_prefix+k]) for k in ["","_lo","_hi"]]
        assert lo<=p<=hi and r["paired_estimates_for_sd_ratio"]=="4000"
        bold=(case==98)
        art.append(node(2.6,y,label,r"font=\fnormal"+(r"\bfseries" if bold else "")))
        c="teal" if bold else "navy"
        art.append(line(x(lo),y,x(hi),y,c+",line width=0.8pt"))
        for v in (lo,hi):art.append(line(x(v),y-0.8,x(v),y+0.8,c+",line width=0.6pt"))
        art.append(rf"\fill[{c}] ({x(p):.4f},{y:.3f}) circle[radius=0.82mm];")
        art.append(node(103,y,f"{p:.4f}",r"font=\fnormal\bfseries,text="+c,anchor="east"))
        art.append(node(135.4,y,f"{lo:.4f}--{hi:.4f}",r"font=\fsmall",anchor="east"))
    art.append(line(x(.9),49.4,x(1.02),49.4,"axis,line width=0.5pt"))
    for pct in [90,92,94,96,98,100,102]:
        art.append(line(x(pct/100),49.4,x(pct/100),50.2,"axis,line width=0.5pt"))
        art.append(node(x(pct/100),52.1,f"{pct/100:.2f}",r"font=\fsmall,text=muted",anchor="center"))
    art.append(node(65.5,57.1,"Empirical SD ratio (JLN / PGMM)",r"font=\fnormal\bfseries,text=muted",anchor="center"))
    art+=panel(65.0,"(b)","Cell-effect tests and intervals")
    art += [
        node(0.8,71.8,r"Variance",r"font=\fsmall\bfseries,text=muted"),
        node(0.8,76.8,r"\((1/\gamma)\)",r"font=\fsmall\bfseries,text=muted"),
        node(16.6,71.8,r"Fold",r"font=\fsmall\bfseries,text=muted",anchor="center"),
        node(16.6,76.8,r"change",r"font=\fsmall\bfseries,text=muted",anchor="center"),
        node(34.5,76.8,r"Datasets",r"font=\fsmall\bfseries,text=muted",anchor="east"),
        node(59.5,71.8,r"Rejection, \% (count)",r"font=\fsmall\bfseries",anchor="center"),
        node(110.7,71.8,r"95\% coverage, \% (count)",r"font=\fsmall\bfseries",anchor="center"),
        line(36.3,74,81.5,74,"light,line width=0.45pt"),
        line(84.4,74,135.6,74,"light,line width=0.45pt"),
    ]
    for xx,txt,colour in [(54,"JLN","teal"),(80.3,"PGMM","plum"),(106.2,"JLN","teal"),(135.2,"PGMM","plum")]:
        art.append(node(xx,76.8,txt,r"font=\fsmall\bfseries,text="+colour,anchor="east"))
    art.append(line(0.35,79.5,135.7,79.5,"axis,line width=0.5pt"))
    art.append(rectangle(0.2,92.2,135.8,105.0,"mint"))
    for case,label,y in [(95,"0.05",83.25),(96,"0.05",89.55),(98,"1",95.85),(99,"1",102.15)]:
        name=f"FOCUSED_{case:03d}"
        jln=cases[(name,"JLN_WALD_ROBUST")];pgmm=cases[(name,"PGMM_WALD_ROBUST")]
        n=int(jln["available"]);assert int(pgmm["available"])==n==int(jln["ci_n"])==int(pgmm["ci_n"])
        cols=[(54,jln,"rejected"),(80.3,pgmm,"rejected"),(106.2,jln,"covered"),(135.2,pgmm,"covered")]
        art.extend([node(0.8,y,label),node(16.6,y,f"{float(jln['fold_change']):.2f}",anchor="center"),
                    node(34.5,y,f"{n:,}",anchor="east")])
        for xx,row,field in cols:
            k=int(row[field])
            # Match reported scientific rounding, including 99.4666... and 4.95%.
            percent=float(row["rate"] if field=="rejected" else row["inclusion"])*100
            assert abs(percent-100*k/n)<1e-7
            art.append(node(xx,y,f"{percent:.1f} ({k:,})",r"font=\fnormal",anchor="east"))
    art.append(line(.35,105.25,135.65,105.25,"axis,line width=0.5pt"))
    return PREAMBLE+"\n".join(art)+"\n"+POSTAMBLE


