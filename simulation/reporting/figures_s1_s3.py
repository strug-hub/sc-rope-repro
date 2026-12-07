"""Typeset S1--S3 as publication-sized vector artwork from the frozen plot data.

Requires ReportLab and Arial TrueType fonts (set SCROPE_FONT_DIR if needed).
Run from any directory; --data and --out can override the project defaults.
"""
import argparse
import csv
import os
from collections import defaultdict
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data/calibration/Data-S1-calibration.csv"
WIDTH = 136 * mm
HEIGHT = 426
INK = colors.HexColor("#183658")
DARK = colors.HexColor("#1B3B5F")
PANEL_INK = colors.HexColor("#1B3B5F")
MUTED = colors.HexColor("#47596A")
REF = colors.HexColor("#586674")
TINT = colors.HexColor("#EFF3F7")
CONNECT = colors.HexColor("#D7E0E8")
GRID = colors.HexColor("#DCE3EA")
J = "JLN_WALD_ROBUST"
M = "JLN_WALD_MODEL"
N = "NEBULA_LN_MODEL_WALD"
P = "PGMM_WALD_ROBUST"
H = "HL_WALD_ROBUST"
NH = "NEBULA_HL_MODEL_WALD"
E = "EDGER_NATIVE_ROBUST_QL_F"
# Panel assignments come from reporting/calibration.py. Each row in S1 names the methods it displays.
STYLE = {
    J: ("Robust JLN", "#A74722", "circle", (), True),
    M: ("Model-based JLN", "#394D64", "square", (4, 2, 1, 2), False),
    N: ("NEBULA-LN", "#414955", "square", (4, 2), False),
    P: ("Robust PGMM", "#60527E", "diamond", (1.5, 2.5), True),
    H: ("Robust corrected HL", "#175B9A", "pentagon", (4, 2), False),
    NH: ("NEBULA-HL", "#414955", "square", (1.5, 2), False),
    E: ("edgeR pseudobulk", "#2E608B", "triangle", (5, 2, 1, 2), False),
}
COUNTS = {"S1": (8, 8, 8, 8, 8, 8), "S2": (7, 10, 7, 10, 10, 14),
          "S3": (9, 9, 12, 12, 12, 12)}
DISP = [(0.1, 0.1), (0.1, 1), (1, 0.1), (1, 1)]
DONORS = [30, 50, 100, 200]


def figure_data(path):
    panels = defaultdict(list)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            for panel in row["drawn_panels"].split(";"):
                if panel.strip():
                    panels[panel.strip()].append(row)
    for name, counts in COUNTS.items():
        assert tuple(len(panels[name + letter]) for letter in "ABCDEF") == counts, name
    return panels


def text(c, x, y, label, size=8.7, bold=False, colour=INK, align="left"):
    font = "FigureBold" if bold else "Figure"
    c.setFont(font, size)
    c.setFillColor(colour)
    draw = {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[align]
    draw(x, c._pagesize[1]-y, str(label))


def line(c, x1, y1, x2, y2, colour=GRID, weight=.5, dash=()):
    c.setStrokeColor(colour)
    c.setLineWidth(weight)
    c.setDash(list(dash))
    c.line(x1, c._pagesize[1]-y1, x2, c._pagesize[1]-y2)


def block(c, x, y, width, height, colour):
    c.setFillColor(colour)
    c.rect(x, c._pagesize[1]-y-height, width, height, stroke=0, fill=1)


def marker(c, x, y, method, radius=2.4):
    _, col, glyph, _, filled = STYLE[method]
    colour = colors.HexColor(col)
    c.setDash([])
    c.setLineWidth(.95)
    c.setStrokeColor(colour)
    c.setFillColor(colour if filled else colors.white)
    y = c._pagesize[1]-y
    r = radius
    if glyph == "circle":
        c.circle(x, y, r, fill=1, stroke=1)
    elif glyph == "square":
        c.rect(x-r, y-r, 2*r, 2*r, fill=1, stroke=1)
    else:
        if glyph == "diamond":
            pts = [(x,y+r+.45),(x+r+.45,y),(x,y-r-.45),(x-r-.45,y)]
        elif glyph == "pentagon":
            # A point-up open pentagon separates corrected HL from the
            # filled JLN circles, native squares and edgeR triangles in print.
            s = r + .65
            pts = [(x,y+s),(x+.951*s,y+.309*s),(x+.588*s,y-.809*s),
                   (x-.588*s,y-.809*s),(x-.951*s,y+.309*s)]
        else:
            pts = [(x,y+r+.5),(x+r+.6,y-.8*r),(x-r-.6,y-.8*r)]
        path=c.beginPath()
        path.moveTo(*pts[0])
        for point in pts[1:]:
            path.lineTo(*point)
        path.close()
        c.drawPath(path, fill=1, stroke=1)


def legend(c, methods, y, left=None):
    widths=[17+pdfmetrics.stringWidth(STYLE[m][0],"Figure",8.45) for m in methods]
    gap = 12
    total=sum(widths)+gap*(len(widths)-1)
    x=(WIDTH-total)/2 if left is None else left
    if left == "right":
        x=WIDTH-total-4
    for method,width in zip(methods,widths):
        label, col, _, dash, _=STYLE[method]
        line(c,x,y-2,x+13,y-2,colors.HexColor(col),1,dash)
        marker(c,x+6.5,y-2,method,2.2)
        text(c,x+16.5,y+.6,label,8.45)
        x+=width+gap
    return total


def group_heading(c, y, title, methods=None):
    # The strip carries the panel group's actual axis/scenario, not a decorative title.
    block(c,1,y,WIDTH-2,16,TINT)
    block(c,1,y,2,16,PANEL_INK)
    text(c,8,y+11.35,title,9.35,True,DARK)
    if methods:
        total=legend(c,methods,y+9.9,"right")
        assert 8+pdfmetrics.stringWidth(title,"FigureBold",9.35)+5 < WIDTH-total-4


def panel_title(c, x, y, letter, title):
    block(c,x,y-8.8,11,10.8,PANEL_INK)
    text(c,x+5.5,y-.25,letter,8.4,True,colors.white,"center")
    text(c,x+15,y,title,9,True,DARK)


def position(row, axis):
    if axis == "donors":
        return int(row["donors"])
    if axis == "dispersion":
        return DISP.index((float(row["donor_nu"]),float(row["cell_multiplier_variance_1_over_gamma"])))
    if axis == "source":
        return ["DONOR","CELL","BOTH"].index(row["mechanism"])
    assert axis=="severity"
    return next(i for i,z in enumerate(("_MILD_","_MEDIUM_","_MIDDLE_","_STRONG_")) if z in row["case_id"])


def axis_values(axis, rows):
    if axis == "donors":
        xs=sorted({int(r["donors"]) for r in rows})
        return xs,[str(x) for x in xs]
    if axis == "dispersion":
        return list(range(4)),["0.1, 0.1","0.1, 1","1, 0.1","1, 1"]
    if axis == "source":
        return list(range(3)),["Donor only","Cell only","Both"]
    return list(range(4)),["log(1.1)","log(1.25)","log(2)","2"]


def values_for_panel(rows, methods, axis, limits, ratio=False):
    output={}
    assert set(r["method_route"] for r in rows)==set(methods)
    for r in rows:
        method=r["method_route"]
        x=position(r,axis)
        if ratio:
            t=lo=hi=float(r["mean_se_over_empirical_sd"])
        else:
            lo,t,hi=(100*float(r[k]) for k in ("wilson_95_low","rejection_probability","wilson_95_high"))
        assert limits[0]-1e-6<=lo<=t<=hi<=limits[1]+1e-6
        assert (method,x) not in output
        output[method,x]=(lo,t,hi)
    return output


def trend(c, rows, side, y, axis, methods, limits, ticks, panel_id):
    x0=3+side*(WIDTH/2+1.5)
    left,right=x0+17,x0+WIDTH/2-9
    top,bottom=y+40,y+103
    xs,labs=axis_values(axis,rows)
    values=values_for_panel(rows,methods,axis,limits)
    def X(x):
        return left+10+(right-left-20)*(x-xs[0])/(xs[-1]-xs[0])
    def Y(v):
        return bottom-(bottom-top)*(v-limits[0])/(limits[1]-limits[0])
    for tick in ticks:
        ref=tick==5
        line(c,left,Y(tick),right,Y(tick),REF if ref else GRID,.8 if ref else .40,(3,2) if ref else ())
        text(c,left-3,Y(tick)+2.65,str(tick),8.2,False,REF if ref else MUTED,"right")
    for x,lab in zip(xs,labs):
        xx=X(x)
        line(c,xx,bottom,xx,bottom+2.2,MUTED,.5)
        text(c,xx,bottom+12.2,lab,8.3,False,INK,"center")
    annotations=[]
    for mi,m in enumerate(methods):
        col=colors.HexColor(STYLE[m][1])
        shift=(mi-(len(methods)-1)/2)*4.85
        points=[(X(x)+shift,values[m,x]) for x in xs if (m,x) in values]
        if axis=="donors":
            for (xa,(_,a,_)),(xb,(_,b,_)) in zip(points,points[1:]):
                line(c,xa,Y(a),xb,Y(b),col,1,STYLE[m][3])
        for xx,(low,est,high) in points:
            line(c,xx,Y(low),xx,Y(high),col,.75)
            for v in (low,high):
                line(c,xx-1.6,Y(v),xx+1.6,Y(v),col,.75)
            marker(c,xx,Y(est),m)
        # Direct endpoint labels connect the severe hidden-variation result and
        # the shared reference decision to their plotted estimates.
        if panel_id == "S2F" and (m,xs[-1]) in values:
            _,est,_=values[m,xs[-1]]
            offset={J:-4.5,N:6.5,E:-4.5}[m]
            annotations.append((X(xs[-1])+shift-5,Y(est)+offset,f"{est:.1f}",col))
        elif panel_id == "S3B" and m in (J,NH):
            _,est,_=values[m,xs[-1]]
            if m==J:
                assert values[J,xs[-1]][1]==values[H,xs[-1]][1]
            annotations.append((X(xs[-1])+shift-5,Y(est)-4.5,f"{est:.1f}",col))
    for xx,yy,lab,col in annotations:
        text(c,xx,yy,lab,8.15,True,col,"right")


def interval_panel(c, rows, side, y, axis, methods, limits, ticks, ratio=False):
    # Plot discrete exposure/dispersion conditions as rows to make within-setting
    # method comparisons and their Monte Carlo intervals easy to inspect.
    x0=3+side*(WIDTH/2+1.5)
    left,right=x0+(45 if axis=="source" else 32),x0+WIDTH/2-13
    xs,labs=axis_values(axis,rows)
    vals=values_for_panel(rows,methods,axis,limits,ratio)
    top,bottom=y+43,y+99
    ys=[top+(bottom-top)*i/(len(xs)-1) for i in range(len(xs))]
    def X(v):
        return left+(right-left)*(v-limits[0])/(limits[1]-limits[0])
    baseline=1 if ratio else 5
    for k,tick in enumerate(ticks):
        ref=abs(tick-baseline)<1e-8
        xx=X(tick)
        line(c,xx,top-9,xx,bottom+8,REF if ref else GRID,.8 if ref else .38,(3,2) if ref else ())
        text(c,xx,bottom+19.2,f"{tick:g}",8.2,False,REF if ref else MUTED,"center")
    for j,(x,lab,yy) in enumerate(zip(xs,labs,ys)):
        text(c,left-5,yy+2.7,lab,8.35,False,INK,"right")
        if ratio:
            a,b=[X(vals[m,x][1]) for m in methods]
            line(c,a,yy,b,yy,CONNECT,.9)
        for k,m in enumerate(methods):
            if (m,x) not in vals:
                continue
            col=colors.HexColor(STYLE[m][1])
            low,est,high=vals[m,x]
            dy=0 if ratio else (k-(len(methods)-1)/2)*3.75
            at=yy+dy
            if not ratio:
                line(c,X(low),at,X(high),at,col,.8)
                for v in (low,high):
                    line(c,X(v),at-1.55,X(v),at+1.55,col,.8)
            elif abs(X(vals[methods[0],x][1])-X(vals[methods[1],x][1])) < 6.0:
                # Separate near-coincident symbols while retaining their exact horizontal values.
                at+=(-1 if k==0 else 1)*2.05
            marker(c,X(est),at,m,2.3)
            if ratio and side == 1 and x == 2:
                text(c,X(est),at-4.8,f"{est:.2f}",8.15,True,col,"center")


def build(name, rows, out):
    c=Canvas(str(out/f"fig-{name.lower()}.pdf"),pagesize=(WIDTH,408 if name=='S1' else HEIGHT),
             pageCompression=1,initialFontName="Figure",invariant=True)
    c.setTitle(f"Supplementary Figure {name}")
    c.setAuthor("sc-RoPE")
    if name=="S1":
        ybase=4
    else:
        legend(c,[J,N,P,E] if name=="S2" else [J,H,NH],9)
        ybase=21
    for i in range(3):
        y=ybase+i*136
        if name=="S1":
            title=["Cell null rejection (%)","Cell tests across dispersion levels","Donor-effect SE accuracy"][i]
            methods=[J,N] if i<2 else [J,M]
            group_heading(c,y,title,methods)
            panel_names=("Gamma donor random effect","Lognormal donor random effect")
            axis=["donors","dispersion","dispersion"][i]
            xlabel=["Number of independent donors","Cell null rejection (%)","Mean standard error / empirical SD"][i]
            limits,ticks=[((0,12),[0,5,10]),((0,10),[0,5,10]),((.65,1.1),[.7,.8,.9,1,1.1])][i]
        elif name=="S2":
            title=["Added random effects with mean one","Added random effects with mean zero on the log scale","Increasing hidden variation at both levels"][i]
            group_heading(c,y,title)
            panel_names=("Cell null","Donor null") if i<2 else ("Cell null rejection (%)","Donor null rejection (%)")
            axis="source" if i<2 else "severity"
            xlabel="Null rejection (%)" if i<2 else "Variance of each added random effect on the log scale"
            limits,ticks=((0,15),[0,5,10,15]) if i<2 else ((0,40),[0,5,10,20,30,40])
        else:
            title=["Lognormal donor random effects","Donor and cell random effects, log variance log(1.25)","Donor and cell random effects, log variance log(2)"][i]
            group_heading(c,y,title)
            panel_names=("Cell null rejection (%)","Donor null rejection (%)")
            axis="donors"
            xlabel="Number of independent donors"
            limits,ticks=(0,20),[0,5,10,15,20]
        for side in (0,1):
            letter="ABCDEF"[2*i+side]
            x0=3+side*(WIDTH/2+1.5)
            panel_title(c,x0,y+29,letter,panel_names[side])
            if name=="S2":
                methods=[J,N,P]+([E] if side==1 else [])
            elif name=="S3":
                methods=[J,H,NH]
            if axis in ("dispersion","source"):
                interval_panel(c,rows[name+letter],side,y,axis,methods,limits,ticks,ratio=name=="S1" and i==2)
            else:
                trend(c,rows[name+letter],side,y,axis,methods,limits,ticks,name+letter)
        if name=="S1" and i>0:
            text(c,3,y+126.8,"Rows: donor and cell dispersion (ν, 1/γ)",8.15,False,MUTED)
            text(c,WIDTH-3,y+126.8,xlabel,8.5,False,DARK,"right")
        else:
            text(c,WIDTH/2,y+128,xlabel,8.6,False,DARK,"center")
    c.showPage()
    c.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=HERE / "figures-supp")
    args = parser.parse_args()
    font_directory = Path(os.environ.get("SCROPE_FONT_DIR", "/System/Library/Fonts/Supplemental"))
    names = ("Arial.ttf", "Arial Bold.ttf")
    if not (font_directory / names[0]).is_file() and "SCROPE_FONT_DIR" not in os.environ:
        font_directory = Path("/usr/share/fonts/truetype/liberation2")
        names = ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf")
    for tag, file in zip(("Figure", "FigureBold"), names):
        pdfmetrics.registerFont(TTFont(tag, str(font_directory/file)))
    rows = figure_data(args.data)
    args.out.mkdir(parents=True, exist_ok=True)
    for name in COUNTS:
        build(name, rows, args.out)


if __name__ == "__main__":
    main()
