"""Rebuild simulation displays using archived study summaries and test them against the paper."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from figures import build as make_figures
from main_data import assemble
from tables import build as make_tables

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
DATA=ROOT/"data"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def same(file, reference):
    if file.read_bytes()!=reference.read_bytes():
        raise ValueError(f"{file.name} differs from {reference.name}")


def check_csv(rebuilt, reference):
    with reference.open(encoding="utf-8", newline="") as f:
        expected = list(csv.reader(f, strict=True))
    with rebuilt.open(encoding="utf-8", newline="") as f:
        observed = list(csv.reader(f, strict=True))
    if len(observed) != len(expected):
        raise ValueError(f"{rebuilt.name}: expected {len(expected)} rows including header, got {len(observed)}")
    for row_number, (want, got) in enumerate(zip(expected, observed), start=1):
        if len(want) != len(got):
            raise ValueError(f"{rebuilt.name}, row {row_number}: expected {len(want)} fields, got {len(got)}")
        for column, (value, actual) in enumerate(zip(want, got)):
            if actual != value:
                field = expected[0][column]
                raise ValueError(f"{rebuilt.name}, row {row_number}, {field!r}: expected {value!r}, got {actual!r}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,help="New output directory")
    parser.add_argument("--check-figures",action="store_true",help="Compare all pixels at 120 dpi with Poppler pdftoppm")
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    figs=out/"figures"
    tables=out/"tables"
    tables.mkdir()
    with tempfile.TemporaryDirectory() as tmp_name:
        tmp=Path(tmp_name)
        def run(script,*args):
            subprocess.run([sys.executable,"-B",HERE/script,*args],check=True)
        main=assemble(DATA/"integrated")
        with (DATA/"main-panel-data.csv").open(newline="") as f:
            assert [{k:str(v) for k,v in r.items()} for r in main]==list(csv.DictReader(f))
        run("calibration.py","--out",tmp)
        run("scope.py",tmp)
        run("estimation.py","--out",tmp)
        for subdir,name in (("calibration","Data-S1-calibration.csv"),("scope","data-s5-dispersion.csv")):
            check_csv(tmp/name,DATA/subdir/name)
        for p in (DATA/"estimation").glob("*.csv"):
            check_csv(tmp/p.name,p)
        run("donor_tests.py",tmp)
        run("hidden_variation.py",tmp)
        make_tables(tables,tmp)
        subprocess.run(["Rscript","--vanilla",HERE/"small_sample_wald.R",DATA/"table-s13",
                        tables/"table-small-sample-wald.tex"],check=True)
        for f in tables.glob("*.tex"):
            same(f,ROOT/"reference/tables"/f.name)
        subprocess.run([sys.executable, "-B", ROOT/"benchmark/report.py", tmp/"benchmark"], check=True)
        benchmark = tmp/"benchmark/table-s9-benchmark.tex"
        (tables/benchmark.name).write_bytes(benchmark.read_bytes())
        make_figures(figs)
        result={"main_panel_rows":len(main),"exact_tex":sorted(f.name for f in tables.glob("*.tex")),
                "figures":{},"pixel_comparison_dpi":120 if args.check_figures else None}
        for f in sorted(figs.glob("*.pdf")):
            ref=ROOT/"reference/figures"/f.name
            record={"pdf_sha256":sha(f),"reference_pdf_sha256":sha(ref)}
            if args.check_figures:
                for source,stem in ((f,"new"),(ref,"reference")):
                    subprocess.run(["pdftoppm","-r","120","-singlefile",source,tmp/stem],check=True)
                same(tmp/"new.ppm",tmp/"reference.ppm")
                record["matched_raster_sha256"]=sha(tmp/"new.ppm")
            result["figures"][f.name]=record
    (out/"verification.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"Verified {len(result['exact_tex'])} table files and built {len(result['figures'])} figures.")

if __name__=="__main__":
    main()
