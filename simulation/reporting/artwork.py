import argparse
import csv
import re
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

WIDTH = 136 * mm
INK, MUTED, GRID, AXIS = "#183D38", "#435650", "#dce4df", "#8d9d93"
JLN, NEBULA, EDGER = "JLN_WALD_ROBUST", "NEBULA_LN_MODEL_WALD", "EDGER_NATIVE_ROBUST_QL_F"
PG_ROBUST, PG_MODEL = "PGMM_WALD_ROBUST", "PGMM_WALD_MODEL"
# Markers and line patterns identify the methods independently of color.
STYLES = {
    JLN: ("#006F65", "circle", ()),
    NEBULA: ("#334657", "square", (4.5, 2.4)),
    EDGER: ("#9C542B", "triangle", (1.3, 2.1)),
    PG_ROBUST: ("#624977", "diamond", ()),
    PG_MODEL: ("#264f72", "square", ()),
}
COUNTS = (30, 50, 100, 200)


def fonts():
    candidates = [
        (Path("/System/Library/Fonts/Supplemental"), "Arial.ttf", "Arial Bold.ttf"),
        (Path("/usr/share/fonts/truetype/liberation2"), "LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf"),
        (Path("/usr/share/fonts/truetype/dejavu"), "DejaVuSans.ttf", "DejaVuSans-Bold.ttf"),
    ]
    for directory, regular, bold in candidates:
        if (directory / regular).is_file() and (directory / bold).is_file():
            for name, path in (("FigSans", regular), ("FigBold", bold)):
                pdfmetrics.registerFont(TTFont(name, str(directory / path)))
            return
    raise RuntimeError("Install or select an embeddable sans-serif TrueType family with Greek glyphs.")


def percent(row):
    return float(row["rejection_fraction"]) * 100.0


def percent_label(row, include_sign=True):
    value = Decimal(100 * int(row["rejected"])) / Decimal(row["valid_tests"])
    return str(value.quantize(Decimal(".1"), rounding=ROUND_HALF_UP)) + ("%" if include_sign else "")


class Artwork:
    """Vector drawing surface with point units and top-to-bottom ordinate."""
    def __init__(self, path, height):
        self.height = height
        self.pdf = canvas.Canvas(str(path), pagesize=(WIDTH, height), pageCompression=1, invariant=1, initialFontName="FigSans", initialFontSize=8.5, lang="en")
        self.pdf.setTitle("Simulation " + path.stem.replace("-", " "))
        self.pdf.setCreator("sc-RoPE simulation figure build")
        self.used = set()

    def text(self, x, y, s, size=8.5, align="left", bold=False, color=INK):
        font = "FigBold" if bold else "FigSans"
        self.pdf.setFont(font, size)
        self.pdf.setFillColor(HexColor(color))
        operation = {"left": self.pdf.drawString, "right": self.pdf.drawRightString,
                     "center": self.pdf.drawCentredString}[align]
        operation(x, self.height - y, str(s))

    def line(self, x1, y1, x2, y2, color=INK, width=.55, dash=()):
        self.pdf.setStrokeColor(HexColor(color))
        self.pdf.setLineWidth(width)
        self.pdf.setDash(list(dash))
        self.pdf.line(x1, self.height-y1, x2, self.height-y2)
        self.pdf.setDash([])

    def marker(self, x, y, route):
        color, shape, _ = STYLES[route]
        self.pdf.setStrokeColor(HexColor(color))
        self.pdf.setFillColor(HexColor(color) if shape in ("circle","diamond") else white)
        self.pdf.setLineWidth(.9)
        y = self.height-y
        r = 2
        if shape == "circle":
            self.pdf.circle(x,y,r,fill=1)
        elif shape == "square":
            self.pdf.rect(x-r,y-r,r*2,r*2,fill=1)
        else:
            vertices = [(x,y+r+.5), (x-r-.3,y-r), (x+r+.3,y-r)]
            if shape == "diamond":
                vertices = [(x,y+r+.7), (x+r+.5,y), (x,y-r-.7), (x-r-.5,y)]
            p=self.pdf.beginPath(); p.moveTo(*vertices[0])
            for v in vertices[1:]:
                p.lineTo(*v)
            p.close(); self.pdf.drawPath(p,fill=1)

    def rect(self,x,y,w,h,color):
        self.pdf.setFillColor(HexColor(color))
        self.pdf.rect(x,self.height-y-h,w,h,fill=1,stroke=0)

    def open_control(self,x,y):
        self.pdf.setLineWidth(.8)
        self.pdf.setStrokeColor(HexColor("#687970"))
        self.pdf.setFillColor(white)
        self.pdf.circle(x,self.height-y,1.9,stroke=1,fill=1)

    def track(self, row):
        key = (row["main_panel"],row["case_id"],row["method_route"])
        assert key not in self.used, key
        self.used.add(key)

    def ci(self,row,pos,lo,hi,horizontal=True):
        color=STYLES[row["method_route"]][0]
        if horizontal:
            self.line(lo,pos,hi,pos,color,.65)
            for end in (lo,hi):
                self.line(end,pos-1.7,end,pos+1.7,color,.65)
        else:
            self.line(pos,lo,pos,hi,color,.65)
            for end in (lo,hi):
                self.line(pos-1.7,end,pos+1.7,end,color,.65)
        self.track(row)

    def save(self,expected):
        assert len(self.used)==expected, (len(self.used),expected)
        self.pdf.showPage(); self.pdf.save()


def mix(light,dark,fraction):
    a=HexColor(light); b=HexColor(dark)
    return "#" + "".join(f"{round(255*(v+(w-v)*fraction)):02x}" for v,w in zip(a.rgb(),b.rgb()))


def heading(art,letter,title,y,x=3,cue=""):
    art.rect(x,y-9,13,12.5,"#214b43")
    art.text(x+6.5,y+.4,letter,size=9,align="center",bold=True,color="#ffffff")
    art.text(x+18,y+1,title,size=10.25,bold=True,color=INK)
    if cue:
        art.text(WIDTH-4,y+1,cue,size=8.2,align="right",color=MUTED)


def method_key(art,x,y,route,title):
    color,_,dash=STYLES[route]
    art.line(x,y-2.5,x+13,y-2.5,color,.95,dash)
    art.marker(x+6.5,y-2.5,route)
    art.text(x+17,y,title,size=8.15,bold=True,color=color)


def curves(art,panel,x,width,top,bottom,ymax):
    xs=lambda donor: x+5+(donor-30)*(width-10)/170
    ys=lambda rate: bottom-(bottom-top)*rate/ymax
    ticks=(0,5,10,15,20) if ymax==20 else (0,5,10,20,30,40)
    for tick in ticks:
        y=ys(tick)
        if tick==5:
            art.line(x,y,x+width,y,"#525c55",.7,(3,2))
        else:
            art.line(x,y,x+width,y,GRID,.35)
        art.text(x-4,y+2.7,tick,size=8.2,align="right",bold=(tick==5),color=MUTED)
    art.line(x,top,x,bottom,AXIS,.5);art.line(x,bottom,x+width,bottom,AXIS,.5)
    for n in COUNTS:
        art.line(xs(n),bottom,xs(n),bottom+2.5,AXIS,.5)
        art.text(xs(n),bottom+11,n,size=8.2,align="center",color=MUTED)
    art.text(x+width/2,bottom+22,"Total donors",size=8.5,align="center")
    for route in (NEBULA,EDGER,JLN):
        color,_,dash=STYLES[route]
        rows=sorted((r for r in panel if r["method_route"]==route),key=lambda r:int(r["total_donors"]))
        assert [int(r["total_donors"]) for r in rows]==list(COUNTS)
        for a,b in zip(rows,rows[1:]):
            art.line(xs(int(a["total_donors"])),ys(percent(a)),xs(int(b["total_donors"])),ys(percent(b)),color,1 if route==JLN else .85,dash)
        for row in rows:
            xn=xs(int(row["total_donors"]))
            art.ci(row,xn,ys(100*float(row["wilson95_lower"])),ys(100*float(row["wilson95_upper"])),False)
            art.marker(xn,ys(percent(row)),route)


def first_pair(art,data,num,titles,subtitles,short,ymax,condition):
    art.text(3,11,"Donor null rejection (%)",size=10,bold=True,color="#214b43")
    art.text(WIDTH-4,11,condition,size=8.5,align="right",color=MUTED)
    art.line(3,16,WIDTH-3,16,"#94aaa0",.5)
    for j,letter in enumerate(("A","B")):
        x=(26,222)[j]
        heading(art,letter,titles[j],31,x=x-23)
        art.text(x,45,subtitles[j],size=8.1,color=MUTED)
        curves(art,data[f"{num}{letter}"],x,156,52,123,ymax)

    # Compact endpoint table doubles as the legend for both donor curves.
    art.line(3,151,WIDTH-3,151,"#c2d1c9",.5)
    art.text(4,164,"At 200 donors",size=8.55,bold=True)
    methods=((JLN,"JLN robust",110),(NEBULA,"NEBULA-LN",204),(EDGER,"edgeR donor QL",296))
    for route,title,x in methods:
        method_key(art,x,164,route,title)
    art.rect(3,180,WIDTH-6,13.5,"#edf4f1")
    for letter,name,y in zip(("A","B"),short,(176.5,190)):
        art.text(5,y,f"{letter}   {name}",size=8.4,bold=True,color=INK)
        for route,title,x in methods:
            r=next(v for v in data[f"{num}{letter}"] if v["method_route"]==route and v["total_donors"]=="200")
            art.text(x+29,y,percent_label(r),size=9,align="center",bold=True,color=STYLES[route][0])
    art.line(3,194,WIDTH-3,194,"#b0c5ba",.5)


def dot_axis(art,x,width,top,bottom,max_x,ticks):
    convert=lambda val:x+width*val/max_x
    for tick in ticks:
        xp=convert(tick)
        art.line(xp,top,xp,bottom,GRID,.35)
        art.text(xp,bottom+10,tick,size=8,align="center",color=MUTED)
    art.line(convert(5),top,convert(5),bottom,"#525c55",.7,(3,2))
    art.line(x,bottom,x+width,bottom,AXIS,.5)
    return convert


def direct_dot(art,r,y,scale,right):
    route=r["method_route"];color=STYLES[route][0]
    lo,hi=[scale(100*float(r[k])) for k in ("wilson95_lower","wilson95_upper")]
    art.ci(r,y,lo,hi);art.marker(scale(percent(r)),y,route)
    label=percent_label(r);w=pdfmetrics.stringWidth(label,"FigBold",8.4)
    if hi+3+w<=right:
        art.text(hi+3,y+2.7,label,size=8.4,bold=True,color=color)
    else:
        art.text(lo-3,y+2.7,label,size=8.4,bold=True,align="right",color=color)


