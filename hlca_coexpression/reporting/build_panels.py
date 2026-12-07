"""Generate Figure 4 and Supplementary Figure S6 from the selected fits."""
from math import hypot, isclose, log2
from statistics import median

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from settings import HERE, PRIMARY_ONLY, font_file, read_results
WIDTH = 136 * 72 / 25.4
NAVY, COPPER, INK = "#183658", "#A74722", "#203243"
MUTED, RULE, LIGHT = "#506678", "#C4CED6", "#E0E6EB"
BASAL, CLUB, AT2, LOWER, ALVEOLAR, ION = (
    "respiratory basal cell", "club cell", "pulmonary alveolar type 2 cell",
    "epithelial cell of lower respiratory tract", "epithelial cell of alveolus of lung", "ionocyte",
)
LABELS = {BASAL:"Basal", CLUB:"Club", AT2:"Alveolar type 2", LOWER:"Lower resp. epithelium",
          ALVEOLAR:"Alveolar epithelium", ION:"Ionocyte"}
GENES = ("SLC26A9", "SLC6A14")

def read(name):
    return read_results(name)

def key(row):
    return row["gene"], row["cell_type"]

class Panel:
    """Drawing coordinates in typographic points from the top left."""
    def __init__(self, filename, height, title):
        self.height = height
        self.c = Canvas(str(HERE/filename), pagesize=(WIDTH, height), invariant=1,
                        initialFontName="Arial")
        self.c.setTitle(title)
        self.c.setAuthor("sc-RoPE")

    def text(self, x, y, s, size=8, color=INK, face="Arial", align="left"):
        self.c.setFont(face, size)
        self.c.setFillColor(HexColor(color))
        draw = {"left":self.c.drawString, "right":self.c.drawRightString,
                "center":self.c.drawCentredString}[align]
        draw(x, self.height-y, s)

    def line(self, x1, y1, x2, y2, color=RULE, weight=.45):
        self.c.setStrokeColor(HexColor(color))
        self.c.setLineWidth(weight)
        self.c.line(x1,self.height-y1,x2,self.height-y2)

    def rectangle(self, x, y, w, h, fill):
        self.c.setFillColor(HexColor(fill))
        self.c.rect(x,self.height-y-h,w,h,fill=1,stroke=0)

    def symbol(self, x,y, r, fill, stroke, diamond=False):
        c=self.c
        c.setStrokeColor(HexColor(stroke))
        c.setFillColor(HexColor(fill))
        c.setLineWidth(.85)
        if diamond:
            shape=c.beginPath()
            for i,(dx,dy) in enumerate([(0,r),(r,0),(0,-r),(-r,0)]):
                (shape.moveTo if i==0 else shape.lineTo)(x+dx,self.height-y+dy)
            shape.close()
            c.drawPath(shape,stroke=1,fill=1)
        else:
            c.circle(x, self.height-y,r,fill=1,stroke=1)

    def heading(self, y, letter, title):
        self.rectangle(0,y-8.5,11,11,NAVY)
        self.text(5.5,y,letter,8.3,"#FFFFFF","ArialBold","center")
        self.text(16,y,title,9.5,NAVY,"ArialBold")
        self.line(0,y+6,WIDTH,y+6,NAVY,.65)

    def save(self):
        self.c.showPage()
        self.c.save()

def extract_association_map():
    """Keep the vector contents through the last legend entry of the original Panel A."""
    from pypdf import PdfReader, PdfWriter

    original = HERE / "figure-4.pdf"
    writer = PdfWriter()
    page = writer.add_page(PdfReader(original).pages[0])
    stream = page.get_contents()
    operations = stream.operations
    last_label, = [i for i,(args,op) in enumerate(operations)
                   if op == b"Tj" and str(args[0]) == "Below detection threshold"]
    last = next(i for i in range(last_label+1,len(operations)) if operations[i][1] == b"ET")
    assert PRIMARY_ONLY or any(op==b"Tj" and str(args[0])=="B" for args,op in operations[last+1:])
    stream.operations = operations[:last+1]
    page.replace_contents(stream)
    page.mediabox.lower_left = (0,142)
    page.cropbox.lower_left = (0,142)
    with (HERE/"association-map.pdf").open("wb") as out:
        writer.write(out)


def se_panel(primary):
    p = Panel("same-fit-uncertainty.pdf", 171, "Paired standard errors for the 49 primary JLN fits")
    p.heading(10, "B", "Model-based and donor-robust uncertainty on the same fit")
    left, right = 103, WIDTH - 10

    def xpos(value):
        return left + (log2(value) + 1) / 3 * (right - left)

    for val in [.5, .75, 1, 1.5, 2, 3, 4]:
        x = xpos(val)
        p.line(x, 26, x, 127, NAVY if val == 1 else LIGHT, .8 if val == 1 else .38)
        p.line(x, 127, x, 129.5, MUTED)
        p.text(x, 139, f"{val:g}", 7.5, MUTED, align="center")
    p.text(0, 27, "Cell type", 7.8, NAVY, "ArialBold")
    p.text(92, 27, "Pairs", 7.8, NAVY, "ArialBold", "right")

    # Keys give (model-based q < 0.05, donor-robust q < 0.05).
    both, model_only, neither = (True, True), (True, False), (False, False)
    styles = {
        both: (2.15, NAVY, NAVY, False),
        model_only: (3, COPPER, COPPER, True),
        neither: (1.95, "#FFFFFF", MUTED, False),
    }
    calls = {group: set() for group in styles}
    ratios = []
    for index, (ct, label) in enumerate(LABELS.items()):
        y = 38 + 16 * index
        rows = sorted((row for row in primary.values() if row["cell_type"] == ct),
                      key=lambda row: float(row["robust_model_se_ratio"]))
        p.text(0, y + 2.6, label, 7.8)
        p.text(92, y + 2.6, str(len(rows)), 7.7, MUTED, align="right")
        p.line(left, y + 8, right, y + 8, LIGHT, .35)
        placed = []
        for row in rows:
            ratio = float(row["robust_se"]) / float(row["model_se"])
            assert isclose(ratio, float(row["robust_model_se_ratio"]), rel_tol=1e-12)
            assert .5 < ratio < 4 and row["paired_available"] == "TRUE"
            ratios.append(ratio)
            group = float(row["model_q_common49"]) < .05, float(row["q_global49"]) < .05
            assert group in styles, "A donor-robust-only pair would need its own symbol."
            calls[group].add(key(row))
            radius, fill, stroke, diamond = styles[group]
            x = xpos(ratio)
            for offset in (0, -5, 5, -6, 6):
                if all(hypot(x-px, offset-py) > radius + pr + .4 for px,py,pr in placed):
                    break
            else:
                raise ValueError(f"Cannot separate markers in {ct}.")
            placed.append((x, offset, radius))
            p.symbol(x, y + offset, radius, fill, stroke, diamond)

    assert len(ratios) == 49 and sum(r > 1 for r in ratios) == 31 and round(median(ratios), 2) == 1.12
    assert calls[model_only] == {("MUC5AC", BASAL), ("EHF", CLUB), ("SLC6A14", ALVEOLAR)}
    assert [len(calls[group]) for group in (both, model_only, neither)] == [18, 3, 28]
    p.text((left+right)/2, 153, "Donor-robust SE / model-based SE", 8, NAVY, "ArialBold", "center")
    p.text(0, 167, "BH q < 0.05", 7.8, NAVY, "ArialBold")
    for x, group, label in [(68, both, "Both tests"), (163, model_only, "Model-based only"),
                            (296, neither, "Neither test")]:
        p.symbol(x, 164.5, *styles[group])
        p.text(x+8, 167, f"{label} ({len(calls[group])})", 7.8)
    p.save()

def format_num(v):
    return f"{v:.2f}".replace("-","−")

def qvalue(v):
    if v < .0001:
        mantissa, exponent = f"{v:.1e}".split("e")
        return f"{mantissa}e{int(exponent)}".replace("-","−")
    return f"{v:.2g}" if v<.1 else f"{v:.3f}"

def pc_panel(primary,pcs):
    p=Panel("pc-modifiers.pdf",365,"CFTR co-expression with SLC26A9 and SLC6A14 before and after PC adjustment")
    focus=[(gene,AT2) for gene in GENES]
    other=[("SLC26A9",ALVEOLAR)]+[("SLC6A14",ct) for ct in (BASAL,CLUB,LOWER,ALVEOLAR,ION)]
    show=focus+other
    assert set(show)=={k for k in primary if k[0] in GENES} and len(show)==8
    p.symbol(94,5,2.5,COPPER,COPPER)
    p.text(101,7.7,"Primary",7.8)
    p.symbol(162,5,2.5,"#FFFFFF",NAVY)
    p.text(169,7.7,"With three expression PCs",7.8)
    left,right=101,244
    for y,letter,title,rows,lo,hi,ticks in (
        (25,"A","Alveolar type 2 cells",focus,-.2,1.32,[0,.4,.8,1.2]),
        (133,"B","Other eligible cell types",other,-4.2,5.1,[-4,-2,0,2,4]),
    ):
        p.heading(y,letter,title)
        p.text(0,y+19,"Modifier",7.6,MUTED,"ArialBold")
        p.text((left+right)/2,y+19,"Within-donor CFTR log slope",7.6,MUTED,"ArialBold","center")
        p.text(344,y+19,"Slope [95% CI]",7.6,MUTED,"ArialBold","right")
        p.text(WIDTH-1,y+19,"BH q",7.6,MUTED,"ArialBold","right")
        xval=lambda value: left+(value-lo)/(hi-lo)*(right-left)
        first=y+33
        last=first+(len(rows)-1)*31
        for v in ticks:
            x=xval(v)
            p.line(x,first-6,x,last+14,NAVY if v==0 else LIGHT,.65 if v==0 else .38)
            p.text(x,last+24,f"{v:g}".replace("-","−"),7.2,MUTED,align="center")
        for idx,k in enumerate(rows):
            gene,ct=k
            mid=first+idx*31
            p.text(0,mid+2,gene,8.6,INK,"ArialItalic")
            if letter=="B":
                p.text(0,mid+11,LABELS[ct]+(" (sparse)" if ct==ION else ""),7.5,MUTED)
            if idx:
                p.line(0,mid-11,WIDTH,mid-11,LIGHT,.36)
            for r,offset,color,open_point in ((primary[k],0,COPPER,False),(pcs[k],10,NAVY,True)):
                b,a,z,q=(float(r[v]) for v in ("beta","ci_lower","ci_upper","q_global49"))
                assert r["available"]=="TRUE" and lo<a<b<z<hi
                assert isclose(z-b,1.95996398454*float(r["robust_se"]),rel_tol=1e-7)
                yy=mid+offset
                p.line(xval(a),yy,xval(z),yy,color,1.05)
                for val in [a,z]:
                    p.line(xval(val),yy-2,xval(val),yy+2,color,.7)
                p.symbol(xval(b),yy,2.55,"#FFFFFF" if open_point else color,color)
                p.text(344,yy+2.5,f"{format_num(b)}  [{format_num(a)}, {format_num(z)}]",7.65,color,align="right")
                p.text(WIDTH-1,yy+2.5,qvalue(q),7.65,color,align="right")
    p.save()

if __name__=="__main__":
    for name,file in [("Arial","Arial.ttf"),("ArialBold","Arial Bold.ttf"),("ArialItalic","Arial Italic.ttf")]:
        pdfmetrics.registerFont(TTFont(name,str(font_file(file))))
    selected=[r for r in read("results_long_686.csv") if r["arm"]=="v041_selected"]
    primary={key(r):r for r in selected if r["specification_id"]=="R0_reference"}
    pcs={key(r):r for r in selected if r["specification_id"]=="R5_state"}
    frozen={key(r):r for r in read("R0_selected_49.csv")}
    assert len(primary)==49 and set(primary)==set(frozen)
    if not PRIMARY_ONLY:
        assert set(primary)==set(pcs)
    for k,r in primary.items():
        assert all(r[field]==frozen[k][field] for field in ("beta","model_se","robust_se","p","q_global49","model_q_common49"))
        if not PRIMARY_ONLY:
            assert r["n_cells"]==pcs[k]["n_cells"] and r["n_donors"]==pcs[k]["n_donors"]
    extract_association_map()
    se_panel(primary)
    if not PRIMARY_ONLY:
        pc_panel(primary,pcs)
