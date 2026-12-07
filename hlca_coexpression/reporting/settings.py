"""Arguments shared by the manuscript display generators."""
import argparse
import csv
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--results", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--primary", action="store_true")
parser.add_argument("--font-dir", type=Path)
args = parser.parse_args()
DATA, HERE, PRIMARY_ONLY = args.results, args.out, args.primary


def read_results(name):
    path = DATA / name
    if name == "results_long_686.csv" and not path.is_file():
        path = DATA / "results_long.csv"
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def font_file(filename):
    """Use user-supplied Arial, or the open Vera family distributed with ReportLab."""
    if args.font_dir is not None:
        path = args.font_dir / filename
        if not path.is_file():
            raise FileNotFoundError(path)
        return path
    import reportlab
    fallback = {"Arial.ttf": "Vera.ttf", "Arial Bold.ttf": "VeraBd.ttf",
                "Arial Italic.ttf": "VeraIt.ttf"}
    return Path(reportlab.__file__).resolve().parent / "fonts" / fallback[filename]
