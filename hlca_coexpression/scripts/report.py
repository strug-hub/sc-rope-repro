#!/usr/bin/env python3
"""Build the paper’s tables and figure panels from a specified HLCA result directory."""
import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--primary", action="store_true", help="Figure 4 and Table S10 only")
    parser.add_argument("--font-dir", type=Path, help="Folder with the three Arial TTFs used for the paper figures")
    args = parser.parse_args()
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error("--out must name a new or empty directory")
    args.out.mkdir(parents=True, exist_ok=True)
    scripts = ["build_displays.py", "build_panels.py", "build_tables.py"]
    if not args.primary:
        scripts += ["build_at2.py", "build_workbook.py"]
    with TemporaryDirectory(dir=args.out) as staging:
        tmp = Path(staging)
        options = ["--results", str(args.results.resolve()), "--out", str(tmp.resolve())]
        if args.primary:
            options.append("--primary")
        if args.font_dir is not None:
            options.extend(["--font-dir", str(args.font_dir.resolve())])
        for script in scripts:
            subprocess.run([sys.executable, str(ROOT / "reporting" / script), *options], check=True)
        outputs = ["association-map.pdf", "same-fit-uncertainty.pdf", "hlca-primary-results.tex"]
        if not args.primary:
            outputs += ["pc-modifiers.pdf", "hlca-at2.tex", "hlca-sensitivity-results.tex", "hlca-pair-results.xlsx"]
        for name in outputs:
            copyfile(tmp / name, args.out / name)
    print("Rebuilt " + ", ".join(outputs))

if __name__ == "__main__":
    main()
