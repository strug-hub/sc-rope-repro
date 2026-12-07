import csv
from decimal import Decimal
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data/main-panel-data.csv"
WIDTH = 136 * mm
METHODS = (
    ("JLN_WALD_ROBUST", "sc-RoPE JLN robust", "#00776A"),
    ("NEBULA_LN_MODEL_WALD", "NEBULA-LN", "#344D5D"),
    ("EDGER_NATIVE_ROBUST_QL_F", "edgeR donor QL", "#A64A18"),
)
FOLDS = (Decimal("1.0"), Decimal("1.2"), Decimal("1.5"))
DONORS = (30, 50, 100, 200)
INK = "#203C3B"
DARK = "#162422"
GRAY = "#44554F"
RULE = "#A6B3AE"
WHITE = "#FFFFFF"


def register_fonts():
    families = (
        ("/System/Library/Fonts/Supplemental", "Arial.ttf", "Arial Bold.ttf"),
        ("/usr/share/fonts/truetype/liberation2", "LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf"),
        ("/usr/share/fonts/truetype/dejavu", "DejaVuSans.ttf", "DejaVuSans-Bold.ttf"),
    )
    for folder, regular, bold in families:
        paths = [Path(folder) / fn for fn in (regular, bold)]
        if all(p.is_file() for p in paths):
            for key, path in zip(("Regular", "Bold"), paths):
                pdfmetrics.registerFont(TTFont(key, str(path)))
            return
    raise RuntimeError("A sans-serif font family with regular and bold faces is required.")


def read_rates():
    rates = {}
    with DATA.open(newline="") as fp:
        for row in csv.DictReader(fp):
            if row["main_panel"] != "2C":
                continue
            key = (row["method_route"], int(row["total_donors"]), Decimal(row["generating_fold_change"]))
            denominator = int(row["valid_tests"])
            assert denominator == 1000 and row["target"] == "z" and Decimal(row["threshold"]) == Decimal("0.05")
            rate = Decimal(100 * int(row["rejected"])) / denominator
            assert rate == 100 * Decimal(row["rejection_fraction"]) and key not in rates
            rates[key] = rate
    assert set(rates) == {(m, n, f) for m, _, _ in METHODS for n in DONORS for f in FOLDS}
    return rates


class Panel:
    def __init__(self, filename, height):
        self.height = height
        self.canvas = Canvas(str(HERE / filename), pagesize=(WIDTH, height), pageCompression=1,
                             initialFontName="Regular", invariant=True)
        self.canvas.setTitle("Simulation study, Figure 2C")
        self.canvas.setAuthor("sc-RoPE")
        self.values = set()

    def text(self, x, y, value, size=8.5, *, align="left", color=INK, bold=False):
        c = self.canvas
        c.setFont("Bold" if bold else "Regular", size)
        c.setFillColor(colors.HexColor(color))
        draw = {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[align]
        draw(x, self.height-y, str(value))

    def line(self, x1, y1, x2, y2, color=RULE, width=.45):
        c = self.canvas
        c.setStrokeColor(colors.HexColor(color))
        c.setLineWidth(width)
        c.line(x1, self.height-y1, x2, self.height-y2)

    def rect(self, x, y, width, height, color):
        self.canvas.setFillColor(colors.HexColor(color))
        self.canvas.rect(x, self.height-y-height, width, height, stroke=0, fill=1)

    def value(self, rates, key, x, y, **opts):
        assert key not in self.values
        self.values.add(key)
        self.text(x, y, f"{rates[key]:.1f}", **opts)

    def title(self, left, right):
        self.line(3, 2, WIDTH-3, 2, "#A5B9B1", .6)
        self.rect(3, 6, 13, 12.6, "#244B46")
        self.text(9.5, 15.8, "C", 9.5, align="center", color=WHITE, bold=True)
        self.text(21, 15.2, left, 10.15, bold=True)
        self.text(WIDTH-3, 15.1, right, 8.0, color=GRAY, align="right")

    def finish(self):
        assert len(self.values) == 36
        self.canvas.showPage()
        self.canvas.save()


def heat_color(rate):
    # Single linear scale for the rejection-rate heatmap. Negative values
    # or values above the plotted range are never truncated silently.
    r = float(rate)
    assert 0 <= r <= 55
    channels = (.9638-.01413*r, .9735-.01086*r, .9645-.01107*r)
    return "#" + "".join(f"{round(255*c):02x}" for c in channels)


def contrast(left, right):
    def luminance(hexcode):
        rgb = colors.HexColor(hexcode).rgb()
        return sum(w*(x/12.92 if x <= .04045 else ((x+.055)/1.055)**2.4)
                   for w, x in zip((.2126, .7152, .0722), rgb))
    a,b = sorted((luminance(left), luminance(right)))
    return (b + .05) / (a + .05)


def favorite(rates):
    panel = Panel("a.pdf", 131)
    panel.title("Donor rejection under the null and alternatives", "Moderate design · rejection (%)")
    left, gap, right = 57, 6, WIDTH-3
    group_width = (right-left-2*gap)/3
    cell = group_width/4
    panel.text(3, 53, "Donor fold", 8.35, bold=True)
    panel.text(3, 63.2, "change", 8.35, bold=True)
    for j, (method, name, color) in enumerate(METHODS):
        start = left+j*(group_width+gap)
        panel.text(start+group_width/2, 34, name, 9.2, color=color, align="center", bold=True)
        panel.text(start+group_width/2, 48.4, "Total donors", 8.25, align="center")
        for k, n in enumerate(DONORS):
            x = start+cell*(k+.5)
            panel.text(x, 62, n, 8.7, align="center", bold=True)
            for i, f in enumerate(FOLDS):
                top = 68+i*19.5
                key = method, n, f
                bg = heat_color(rates[key])
                # Text is readable across the full tonal range, including grayscale.
                fg = max((DARK, WHITE), key=lambda c: contrast(c,bg))
                assert contrast(fg,bg) >= 4.5
                panel.rect(x-cell/2+.55, top, cell-1.10, 18.0, bg)
                panel.value(rates, key, x, top+12.5, size=9.65, align="center", color=fg, bold=True)
    for i, label in enumerate(("1.0× null","1.2×","1.5×")):
        panel.text(3, 80.5+19.5*i, label, 9.1, bold=True)
    panel.finish()


