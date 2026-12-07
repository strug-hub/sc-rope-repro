"""Rebuild the eight simulation figures from the published summaries."""
import csv
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import artwork
import dispersion_precision_data as precision
import figure_2c
import figure_3
import figures_12
from pypdf import PdfReader, PdfWriter

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def csvrows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def dispersion_source():
    """Update the coordinates of all 36 pairs of whiskers and points in the Figure S4 layout."""
    rows = {(r["target"], r["scenario"], int(r["donors"]), r["test"]): r
            for r in csvrows(DATA / "scope/data-s5-dispersion.csv") if r["shown_in_figure_s4"] == "1"}
    ordered = []
    for target, level in (("z", "DONOR"), ("x", "CELL")):
        profiles = ["BASELINE"] + [f"{level}_{suffix}" for suffix in ("INDEPENDENT", "MAGNITUDE", "DIRECTIONAL")]
        if target == "x":
            profiles.append("EXTRA_NB_NOISE")
        for donors, x0 in ((30, 5), (200, 11.2)):
            for profile in profiles:
                for method in ("MODEL", "ROBUST"):
                    row = rows[target, profile, donors, "JLN_WALD_" + method]
                    ordered.append([x0 + 100 * float(row[k]) * .449 for k in
                                    ("wilson95_lower", "wilson95_upper", "rejection_fraction")])
    lines = (HERE / "figure_s4.tex").read_text().splitlines(keepends=True)
    indices = [i for i, s in enumerate(lines) if re.match(r"\\draw\[(?:slate|teal),line width=\.68pt\]", s)]
    assert len(indices) == len(ordered) == 36
    for i, (lo, hi, p) in zip(indices, ordered):
        coords = iter((f"{lo:.4f}", f"{hi:.4f}"))
        lines[i] = re.sub(r"(?<=\()[.\d]+(?=,)", lambda _: next(coords), lines[i])
        # The journal PDF retains the five-decimal square centres of the artwork.
        square = lines[i+1].startswith(r"\node")
        width = 5 if square else 4
        if square:
            p = (float(f"{p - .055:.4f}") + float(f"{p + .055:.4f}")) / 2
        lines[i+1] = re.sub(r"(?<=\()[.\d]+(?=,)", f"{p:.{width}f}", lines[i+1])
    return "".join(lines)


def precision_source():
    original = precision.s5(csvrows(DATA / "estimation/data-s2b-precision.csv"))
    preamble = (HERE / "figure_s5.tex").read_text().split(r"\begin{document}")[0]
    body = original.split(r"\begin{document}", 1)[1]
    lines = [line.replace("teal", "copper" if "{JLN};" in line else "ink").replace("mint", "panelshade")
             for line in body.splitlines(keepends=True)]
    return preamble + r"\begin{document}" + "".join(lines)


def build(out):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as path:
        work = Path(path)
        data = defaultdict(list)
        for row in csvrows(DATA / "main-panel-data.csv"):
            data[row["main_panel"]].append(row)
        artwork.fonts()
        figure_2c.HERE = work
        figure_2c.register_fonts()
        figure_2c.favorite(figure_2c.read_rates())
        figures_12.figure1(work, data)
        figures_12.figure2(work, data, work / "a.pdf")
        figure_3.embed_fonts()
        figure_3.option_a(work / "figure-3.pdf", figure_3.read_data(DATA / "main-panel-data.csv"))
        for i in (1, 2, 3):
            f = f"figure-{i}.pdf"
            figures_12.apply_palette(work / f, out / f, i == 2)
        subprocess.run([sys.executable, "-B", HERE / "figures_s1_s3.py", "--out", out], check=True)
        for number, source in ((4, dispersion_source()), (5, precision_source())):
            name = f"fig-s{number}"
            (work / (name + ".tex")).write_text(source)
            p = subprocess.run(["pdflatex","-no-shell-escape","-halt-on-error","-interaction=nonstopmode",
                                name + ".tex"], cwd=work, capture_output=True, text=True)
            if p.returncode:
                raise RuntimeError(p.stdout[-2500:])
            if number == 4:
                figures_12.apply_palette(work / (name + ".pdf"), out / (name + ".pdf"), False)
            else:
                (out / (name + ".pdf")).write_bytes((work / (name + ".pdf")).read_bytes())
