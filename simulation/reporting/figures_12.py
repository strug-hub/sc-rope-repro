"""Draw and label the simulation panels in Figures 1 and 2."""
import csv
from collections import defaultdict
from pathlib import Path
import artwork as shared
import palette
import palette_roles as selected
import subprocess
import sys
import tempfile
from types import SimpleNamespace
from pypdf import PdfReader, PdfWriter, Transformation

def figure1(out,data):
    art=shared.Artwork(out/"figure-1.pdf",342)
    shared.first_pair(art,data,1,("Gamma donor random effect","Lognormal donor random effect"),("Working distribution","Matched mean and variance"),
               ("Gamma","Lognormal"),20,"ν = 1    ·    1/γ = 1")
    shared.heading(art,"C","Dispersion under lognormal donor random effects",211,cue="200 donors")
    art.text(13,229,"ν",align="center",bold=True);art.text(41,229,"1/γ",align="center",bold=True)
    art.rect(3,270,shared.WIDTH-6,36,"#edf4f1")
    art.line(3,270,shared.WIDTH-3,270,"#aebfb5",.5)
    rows=(245,260,281,296)
    for (nu,phi),y in zip(((.1,.1),(.1,1),(1,.1),(1,1)),rows):
        art.text(13,y+2.7,nu,align="center");art.text(41,y+2.7,phi,align="center")
    for route,x,name in ((shared.JLN,63,"JLN robust"),(shared.NEBULA,232,"NEBULA-LN")):
        shared.method_key(art,x+26,229,route,name)
        convert=shared.dot_axis(art,x,138,234,309,20,(0,5,10,15,20))
        for (nu,phi),y in zip((("0p1","0p1"),("0p1","1"),("1","0p1"),("1","1")),rows):
            row=next(r for r in data["1C"] if r["method_route"]==route and f"_V{nu}_PHI{phi}_" in r["case_id"])
            shared.direct_dot(art,row,y,convert,x+138)
    art.text(shared.WIDTH/2,335,"Donor null rejection (%)",align="center")
    art.save(32)


def figure2(out, data, matrix):
    w = shared.WIDTH
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        upper = shared.Artwork(tmp/"upper.pdf", 198)
        shared.first_pair(upper,data,2,("Moderate hidden variation","Extreme hidden variation"),
                        ("Added log variance = log(1.25)","Added log variance = 2"),
                        ("Moderate","Extreme"),40,"Added donor and cell random effects have mean one")
        upper.save(24)
        lower = shared.Artwork(tmp/"lower.pdf",114)
        shared.heading(lower,"D","Cell null rejection from the same PGMM fits",16)
        lower.text(3,34,"Donors",size=8.3,bold=True)
        for route,x,title in ((shared.PG_ROBUST,70,"Donor-robust SE"),(shared.PG_MODEL,219,"Model-based SE")):
            lower.marker(x,31.5,route)
            lower.text(x+7,34,title,size=8.7,bold=True,color=shared.STYLES[route][0])
        convert=shared.dot_axis(lower,42,326,38,87,60,(0,5,10,20,30,40,50,60))
        for n,y in zip(shared.COUNTS,(44,56,68,80)):
            lower.text(17,y+2.7,n,size=8.4,align="center")
            rows=sorted((r for r in data["2D"] if int(r["total_donors"])==n),key=shared.percent)
            lower.line(convert(shared.percent(rows[0])),y,convert(shared.percent(rows[1])),y,"#d5ded9",.6)
            for row in rows:
                shared.direct_dot(lower,row,y,convert,w-3)
        lower.text(w/2,108,"Cell null rejection (%)",align="center")
        lower.save(8)
        panels=[PdfReader(p).pages[0] for p in (tmp/"upper.pdf",matrix,tmp/"lower.pdf")]
        gap=2.5
        height=sum(float(p.mediabox.height) for p in panels)+2*gap
        writer=PdfWriter()
        sheet=writer.add_blank_page(w,height)
        y=height
        for panel in panels:
            y-=float(panel.mediabox.height)
            sheet.merge_transformed_page(panel,Transformation().translate(0,y))
            y-=gap
        writer.add_metadata({"/Title":"Simulation study | Figure 2"})
        with (out/"figure-2.pdf").open("wb") as f:
            writer.write(f)


def apply_palette(source, out, matrix):
    palette.ROLES.update(selected.FULL_FIGURE_ROLES)
    palette.PALETTES[2][2].update(selected.EXTRA[1])
    reader = PdfReader(source)
    new = palette.render_palette(reader, 2, matrix)
    assert selected.drawing_commands(new) == selected.drawing_commands(reader.pages[0])
    writer = PdfWriter()
    writer.add_page(new)
    writer.add_metadata({"/Title":out.stem.replace("figure-","Figure ")})
    with out.open("wb") as stream:
        writer.write(stream)


