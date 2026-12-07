import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist
from math import sqrt

from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

WIDTH = 136 * mm
INK, SUBTLE, GRID, NOMINAL = "#233C38", "#465953", "#D3DBD7", "#52665E"
METHODS = (
    ("JLN_WALD_ROBUST", "JLN robust", "#006F65", "circle"),
    ("PGMM_WALD_ROBUST", "PGMM robust", "#624977", "diamond"),
    ("NEBULA_LN_MODEL_WALD", "NEBULA-LN", "#334657", "square"),
)

@dataclass(frozen=True)
class Panel:
    letter: str
    title: str
    effect: str
    cases: tuple
    conditions: tuple
    maximum: int
    ticks: tuple

PANELS = (
    Panel("A", "Covariate-dependent donor variance", "Between-donor effect of z",
          ("FOCUSED_105","FOCUSED_106"), ("Constant variance","Variance rises with |z|"),
          25, (0,5,10,15,20,25)),
    Panel("B", "Omitted donor-specific slope", "Within-donor effect of x",
          ("FOCUSED_102","FOCUSED_103"), ("No random slope","Omitted random slope"),
          80, (0,20,40,60,80)),
)

@dataclass(frozen=True)
class Estimate:
    rate: float
    lo: float
    hi: float

def read_data(path):
    estimates = {}
    z = NormalDist().inv_cdf(.975)
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["main_panel"] not in ("3A", "3B"):
                continue
            n, k = int(r["valid_tests"]), int(r["rejected"])
            assert n == 1000 and float(r["threshold"]) == .05
            p = k/n
            low, high = (float(r[k]) for k in ("wilson95_lower","wilson95_upper"))
            center = (p+z*z/(2*n))/(1+z*z/n)
            half = z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
            assert abs(p-float(r["rejection_fraction"])) < 1e-9
            assert abs(low-(center-half)) < 1e-8 and abs(high-(center+half)) < 1e-8
            key = r["case_id"],r["method_route"]
            assert key not in estimates
            estimates[key] = Estimate(100*p,100*low,100*high)
    expected = {(c,method[0]) for panel in PANELS for c in panel.cases for method in METHODS}
    assert set(estimates)==expected
    return estimates

def embed_fonts():
    for directory,regular,bold in (
        ("/System/Library/Fonts/Supplemental","Arial.ttf","Arial Bold.ttf"),
        ("/usr/share/fonts/truetype/liberation2","LiberationSans-Regular.ttf","LiberationSans-Bold.ttf"),
        ("/usr/share/fonts/truetype/dejavu","DejaVuSans.ttf","DejaVuSans-Bold.ttf"),
    ):
        paths = [Path(directory)/name for name in (regular,bold)]
        if all(p.is_file() for p in paths):
            for font,path in zip(("FigRegular","FigBold"),paths):
                pdfmetrics.registerFont(TTFont(font,str(path)))
            return
    raise RuntimeError("A supported embeddable font is required.")

class Drawing:
    """Use native PDF points; locations in this file increase downward."""
    def __init__(self,path,height):
        self.h=height
        self.c=canvas.Canvas(str(path),pagesize=(WIDTH,height),pageCompression=1,
                             invariant=1,initialFontName="FigRegular",initialFontSize=8.5,lang="en")
        self.c.setTitle("Simulation Figure 3, option "+path.stem.upper())
        self.rendered=set()

    def text(self,x,y,s,size=8.5,bold=False,color=INK,align="left"):
        c=self.c
        c.setFont("FigBold" if bold else "FigRegular",size)
        c.setFillColor(HexColor(color))
        {"left":c.drawString,"right":c.drawRightString,"center":c.drawCentredString}[align](x,self.h-y,str(s))

    def knockout(self,x,top,w,h):
        self.c.setFillColor(HexColor("#FFFFFF"))
        self.c.rect(x,self.h-top-h,w,h,fill=1,stroke=0)

    def line(self,x,y,x2,y2,color=GRID,width=.5,dash=()):
        c=self.c;c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.setDash(list(dash))
        c.line(x,self.h-y,x2,self.h-y2);c.setDash([])

    def symbol(self,x,y,shape,color,filled=True,r=2.15):
        c=self.c;y=self.h-y
        c.setStrokeColor(HexColor(color));c.setFillColor(HexColor(color if filled else "#FFFFFF"))
        c.setLineWidth(.9)
        if shape=="circle":
            c.circle(x,y,r,fill=1)
        elif shape=="square":
            c.rect(x-r,y-r,r*2,r*2,fill=1)
        else:
            p=c.beginPath();p.moveTo(x,y+r+.6);p.lineTo(x+r+.45,y);p.lineTo(x,y-r-.6)
            p.lineTo(x-r-.45,y);p.close();c.drawPath(p,fill=1)

    def whisker(self,key,point,scale,e,color,vertical=False):
        assert key not in self.rendered
        self.rendered.add(key)
        a,b=scale(e.lo),scale(e.hi)
        if vertical:
            self.line(point,a,point,b,color,.85)
            for end in (a,b):
                self.line(point-1.9,end,point+1.9,end,color,.85)
        else:
            self.line(a,point,b,point,color,.85)
            for end in (a,b):
                self.line(end,point-1.9,end,point+1.9,color,.85)

    def save(self):
        assert len(self.rendered)==12
        self.c.showPage();self.c.save()

def panel_heading(d,p,y):
    d.text(4,y,p.letter,size=11,bold=True,color="#006B60")
    d.text(21,y,p.title,size=10.5,bold=True)
    d.text(WIDTH-4,y,p.effect,size=8.5,color=SUBTLE,align="right")

def grid_x(d,x,w,top,bottom,p,ticks):
    scale=lambda v:x+w*v/p.maximum
    for t in sorted(set(ticks+(5,))):
        pos=scale(t)
        d.line(pos,top,pos,bottom,NOMINAL if t==5 else GRID,.72 if t==5 else .4,(2.5,2.2) if t==5 else ())
        if t in ticks:
            d.text(pos,bottom+11,t,size=8,color=SUBTLE,align="center")
    return scale

def short_value(e):
    return f"{e.rate:.1f}%"

def forest(d,x,right,y,p,case,m,scale,data):
    route,_,color,shape=m
    key=case,route;e=data[key]
    d.whisker(key,y,scale,e,color)
    d.symbol(scale(e.rate),y,shape,color,filled=shape=="circle")
    label=short_value(e);width=pdfmetrics.stringWidth(label,"FigBold",8.4)
    if scale(e.hi)+3+width<=right:
        d.text(scale(e.hi)+3,y+2.8,label,size=8.4,bold=True,color=color)
    else:
        d.text(scale(e.lo)-3,y+2.8,label,size=8.4,bold=True,color=color,align="right")

def option_a(path,data):
    """The original four forests; two comparable conditions side by side per tested effect."""
    d=Drawing(path,244)
    for index,p in enumerate(PANELS):
        top=120*index
        panel_heading(d,p,top+13)
        xs=(92,247);w=130
        for j,(x,case) in enumerate(zip(xs,p.cases)):
            d.text(x,top+31,p.conditions[j],size=9,bold=True)
            scale=grid_x(d,x,w,top+41,top+94,p,p.ticks)
            for i,m in enumerate(METHODS):
                y=top+47+19.5*i
                if j==0:
                    d.symbol(7,y,m[3],m[2],filled=m[3]=="circle")
                    d.text(15,y+2.8,m[1],size=9,bold=True,color=m[2])
                forest(d,x,x+w+1,y,p,case,m,scale,data)
        d.text((xs[0]+xs[1]+w)/2,top+118,"Null rejection (%)",size=8.5,align="center",color=SUBTLE)
    d.line(4,235,16,235,NOMINAL,.72,(2.5,2.2))
    d.text(20,238,"5% nominal",size=8,color=SUBTLE)
    d.line(4,123,WIDTH-4,123,GRID,.55)
    d.save()

