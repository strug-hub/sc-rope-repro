"""Compare displayed text and reference workbook values after regenerating displays."""
import argparse
from math import isclose
from pathlib import Path
from openpyxl import load_workbook
from pypdf import PdfReader

REF = Path(__file__).resolve().parents[1] / "reference/displays"

def same_cell(left, right):
    if isinstance(left, (int, float)) and isinstance(right, (int, float)):
        return isclose(left, right, rel_tol=1e-14, abs_tol=0)
    return left == right


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--primary", action="store_true")
    parser.add_argument("--exact-pdfs", action="store_true", help="require byte identity as well as text identity")
    args = parser.parse_args()
    names = ["association-map.pdf", "same-fit-uncertainty.pdf", "hlca-primary-results.tex"]
    if not args.primary:
        names += ["pc-modifiers.pdf", "hlca-at2.tex", "hlca-sensitivity-results.tex"]
    for name in names:
        src, current = REF / name, args.out / name
        if name.endswith(".pdf"):
            originals, rebuilt = PdfReader(src).pages, PdfReader(current).pages
            if len(originals) != len(rebuilt):
                raise ValueError(f"{name} page count differs")
            for left, right in zip(originals, rebuilt):
                if left.extract_text() != right.extract_text() or tuple(left.cropbox) != tuple(right.cropbox):
                    raise ValueError(f"{name} text or page dimensions differ")
        if name.endswith(".tex") or args.exact_pdfs:
            if src.read_bytes() != current.read_bytes():
                raise ValueError(f"{name} differs from reference")
        print(f"{name} verified")
    if not args.primary:
        old = load_workbook(REF / "hlca-pair-results.xlsx", read_only=True, data_only=True)
        new = load_workbook(args.out / "hlca-pair-results.xlsx", read_only=True, data_only=True)
        if new.sheetnames != old.sheetnames:
            raise ValueError("Workbook sheet names differ")
        for name in old.sheetnames:
            source_rows = list(old[name].values)
            new_rows = list(new[name].values)
            if len(source_rows) != len(new_rows):
                raise ValueError(f"{name} row counts differ")
            for i, (left, right) in enumerate(zip(source_rows, new_rows)):
                if len(left) != len(right):
                    raise ValueError(f"{name} columns differ in row {i+1}")
                for j, (a, b) in enumerate(zip(left, right)):
                    if not same_cell(a, b):
                        raise ValueError(f"{name} row {i+1} column {j+1} differs")
        print("343 selected-fit rows, 130 expression-screen rows and workbook guide verified")


if __name__ == "__main__":
    main()
