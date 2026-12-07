"""Generate the vector source for Figure 4A from the eligibility and fit tables."""
from math import sqrt

from reportlab.lib.colors import Color, HexColor, linearlyInterpolatedColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from settings import HERE, PRIMARY_ONLY, font_file, read_results
PRIMARY = "R0_reference"
STATE = "R5_state"
TYPES = [
    ("respiratory basal cell", ["Basal"]),
    ("club cell", ["Club"]),
    ("pulmonary alveolar type 2 cell", ["Alveolar", "type 2"]),
    ("epithelial cell of lower respiratory tract", ["Lower resp.", "epithelium"]),
    ("epithelial cell of alveolus of lung", ["Alveolar", "epithelium"]),
    ("ionocyte", ["Ionocyte", "sparse support"]),
]
MODELS = [
    (PRIMARY, "Primary"),
    ("R1_dataset", "Dataset indicators"),
    ("R2_quality", "Cell quality"),
    ("R4_log_cftr", r"Log-transformed \textit{CFTR}"),
    (STATE, "Expression PCs"),
    ("S0_smoking_reference", "Reference"),
    ("S1_smoking_adjusted", "Smoking indicators"),
]
NAVY, COPPER = "#183658", "#A74722"
INK, MUTED, RULE = "#21313E", "#4B6071", "#C2CED7"
PAPER, PALE = "#FFFFFF", "#DCE2E5"
WIDTH, HEIGHT = 136 * 72 / 25.4, 405


def read(name):
    return read_results(name)


def pair(row):
    return row["gene"], row["cell_type"]


def eligible_results():
    screen = {pair(r): r for r in read("eligibility_130.csv")}
    primary = {pair(r): r for r in read("R0_selected_49.csv")}
    selected = [r for r in read("results_long_686.csv") if r["arm"] == "v041_selected"]
    assert len(screen) == 130 and len(primary) == 49 and len(selected) in (49, 343)
    assert set(primary) == {k for k, r in screen.items() if r["in_fixed49"] == "TRUE"}
    assert set(primary) == {k for k, r in screen.items()
                            if min(float(r["modifier_pct_raw"]), float(r["cftr_pct_raw"])) > 5}
    assert {k[1] for k in primary} == {k for k, label in TYPES}
    for r in selected:
        if r["specification_id"] == PRIMARY:
            for column in ("beta", "robust_se", "q_global49", "source", "route"):
                assert primary[pair(r)][column] == r[column]
    return screen, primary, selected


def draw_figure(screen, primary, selected):
    for face, file in [("ArialR", "Arial.ttf"), ("ArialB", "Arial Bold.ttf"), ("ArialI", "Arial Italic.ttf")]:
        pdfmetrics.registerFont(TTFont(face, str(font_file(file))))
    c = canvas.Canvas(str(HERE / "figure-4.pdf"), pagesize=(WIDTH, HEIGHT), invariant=1, initialFontName="ArialR")
    c.setTitle("CFTR–modifier associations in healthy lung epithelium")
    c.setAuthor("sc-RoPE")
    def text(x, y, value, size=8, color=INK, font="ArialR", align="left"):
        c.setFont(font, size)
        c.setFillColor(HexColor(color))
        draw = {"left": c.drawString, "center": c.drawCentredString, "right": c.drawRightString}
        draw[align](x, HEIGHT-y, value)

    def line(x1, y1, x2, y2, color=RULE, weight=0.45):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(weight)
        c.line(x1, HEIGHT-y1, x2, HEIGHT-y2)

    def box(x, y, w, h, color):
        c.setFillColor(HexColor(color))
        c.rect(x, HEIGHT-y-h, w, h, stroke=0, fill=1)

    def dot(x, y, radius, fill, edge=MUTED, width=0.4):
        c.setFillColor(fill if isinstance(fill, Color) else HexColor(fill))
        c.setStrokeColor(HexColor(edge))
        c.setLineWidth(width)
        c.circle(x, HEIGHT-y, radius, fill=1, stroke=1)

    def slope_color(value):
        if value < 0:
            return linearlyInterpolatedColor(HexColor(PALE), HexColor("#234F77"), 0, 2, min(-value, 2))
        return linearlyInterpolatedColor(HexColor(PALE), HexColor(COPPER), 0, 4, min(value, 4))

    def head(letter, label, y):
        box(0, y-8.5, 11, 11, NAVY)
        text(5.5, y, letter, 8.3, PAPER, "ArialB", "center")
        text(16, y, label, 9.5, NAVY, "ArialB")

    head("A", "Primary within-donor associations", 10)
    line(0, 16, WIDTH, 16, NAVY, 0.6)
    genes = sorted({g for g, ct in primary})
    xs = [73+i*54.3 for i in range(6)]
    top, pitch = 56.3, 15.3
    y_last = top+(len(genes)-1)*pitch
    bottom = y_last+8
    box(xs[-1]-25.4, 17.2, 51, bottom-17.2, "#F2F5F7")
    text(0, 31, "Modifier", 8, NAVY, "ArialB")
    text(0, 44.5, "Donors", 7.4, MUTED)
    for (ct, label), x in zip(TYPES, xs):
        if len(label) == 1:
            text(x, 32, label[0], 8.4, NAVY, "ArialB", "center")
        else:
            text(x, 25.2, label[0], 8, NAVY, "ArialB", "center")
            sparse = ct == "ionocyte"
            text(x, 34.2, label[1], 7 if sparse else 8, MUTED if sparse else NAVY,
                 "ArialI" if sparse else "ArialB", "center")
        donor_counts = {int(r["n_donors"]) for r in screen.values() if r["cell_type"]==ct}
        assert len(donor_counts)==1
        text(x, 44.5, str(donor_counts.pop()), 7.4, MUTED, align="center")
    line(0, 48.2, WIDTH, 48.2, RULE, 0.6)
    for j, gene in enumerate(genes):
        y = top+pitch*j
        text(0, y+2.7, gene, 8.1, INK, "ArialI")
        for (ct, label), x in zip(TYPES, xs):
            key = gene, ct
            if key not in primary:
                line(x-2, y, x+2, y, "#98A6B0", 0.65)
                continue
            r = primary[key]
            assert r["available"]=="TRUE"
            rad = 6.0*sqrt(float(screen[key]["modifier_pct_raw"])/70)
            if float(r["q_global49"]) < .05:
                dot(x, y, rad+1.45, PAPER, NAVY, 1.05)
            dot(x, y, rad, slope_color(float(r["beta"])), "#596C77", 0.43)
        if j < len(genes)-1:
            line(0, y+pitch/2, WIDTH, y+pitch/2, "#DCE3E8", 0.3)
    line(0, bottom, WIDTH, bottom, NAVY, 0.65)

    # Color describes the signed slope; area describes the fraction of cells detecting the modifier.
    y = bottom+12.5
    text(0, y, "Log slope", 7.8, NAVY, "ArialB")
    x0, sw = 43, 2.1
    for k in range(60):
        color = slope_color(-2+(k+0.5)/10)
        c.setFillColor(color)
        c.rect(x0+k*sw, HEIGHT-y+0.2, sw+.04, 6, fill=1, stroke=0)
    for k, label in [(0,"−2"),(20,"0"),(40,"+2"),(60,"≥4")]:
        text(x0+sw*k, y+8.5, label, 7.1, MUTED, align="center")
    text(191, y, "Modifier detected", 7.8, NAVY, "ArialB")
    for pct,x in [(10,280),(40,319),(70,358)]:
        dot(x, y-2.2, 6*sqrt(pct/70), "#8FA2AE")
        text(x, y+10.8, f"{pct}%", 7.1, MUTED, align="center")
    y += 25
    dot(4.8, y-2.4, 4.65, PAPER, NAVY, 0.95)
    dot(4.8, y-2.4, 3.05, "#95A5AD")
    text(14, y, "Donor-robust q < 0.05", 7.7)
    dot(137, y-2.4, 3.1, "#95A5AD")
    text(146, y, "q ≥ 0.05", 7.7)
    line(224, y-2.4, 231, y-2.4, "#98A6B0", 0.9)
    text(237, y, "Below detection threshold", 7.7)

    if PRIMARY_ONLY:
        c.showPage()
        c.save()
        return

    head("B", "Adjustment for expression principal components", 282)
    line(0, 288, WIDTH, 288, NAVY, 0.6)
    dot(96, 299, 2.7, COPPER, COPPER)
    text(103, 301.7, "Primary", 7.8)
    dot(163, 299, 2.7, PAPER, NAVY, 1)
    text(170, 301.7, "With expression PCs", 7.8)
    text(WIDTH-1, 301.7, "Slope [95% CI]", 7.9, NAVY, "ArialB", "right")
    examples = [("EZR", "respiratory basal cell", "Basal cell", 322),
                ("MUC5B", "club cell", "Club cell", 358)]
    left, right = 83, 267
    def axis_x(value):
        return left + (value+0.5)/2.5*(right-left)
    for tick in [-0.5,0,0.5,1,1.5,2]:
        x=axis_x(tick)
        line(x, 309, x, 375, "#8A9AA7" if tick==0 else "#E2E8EC", 0.7 if tick==0 else .35)
    def number(value):
        return f"{value:.2f}".replace("-","−")
    for gene,ct,name,mid in examples:
        text(1, mid-1, gene, 9.1, INK, "ArialI")
        text(1, mid+10, name, 7.7, MUTED)
        for spec, y, color in [(PRIMARY,mid-5,COPPER),(STATE,mid+7,NAVY)]:
            r, = [r for r in selected if pair(r)==(gene,ct) and r["specification_id"]==spec]
            b,lo,hi = [float(r[k]) for k in ("beta", "ci_lower", "ci_upper")]
            assert r["source"]=="native" and -.5<lo<b<hi<2
            assert abs((hi-lo)/2-1.95996398454*float(r["robust_se"]))<1e-6
            x1,x2=axis_x(lo),axis_x(hi)
            line(x1,y,x2,y,color,1.12)
            for x in (x1,x2):
                line(x,y-2,x,y+2,color,.75)
            dot(axis_x(b),y,3,color if spec==PRIMARY else PAPER,color,1.05)
            text(WIDTH-1,y+2.6,f"{number(b)}  [{number(lo)}, {number(hi)}]",8.15,color,align="right")
    line(0, 340, WIDTH, 340, "#CCD6DE", .4)
    line(left, 375, right, 375, MUTED, .6)
    for tick in [-.5,0,.5,1,1.5,2]:
        x=axis_x(tick)
        line(x,375,x,378,MUTED,.6)
        text(x,387, f"{tick:g}".replace("-","−"),7.4, MUTED, align="center")
    text((left+right)/2, 401, "Within-donor CFTR log slope", 8.1, NAVY, "ArialB","center")
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw_figure(*eligible_results())
