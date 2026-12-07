"""Write the checked scientific data and reading guide with openpyxl."""
import json
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.table import Table, TableStyleInfo
from settings import HERE

data = json.loads((HERE / "sheet-data.json").read_text())
book = Workbook()
book.remove(book.active)
guide = json.loads(Path(__file__).with_name("workbook-guide.json").read_text())
tables = [
    ("Pair results", [data["headers"], *data["full"]], "PairResults"),
    ("Expression screen", [data["screenhead"], *data["screen"]], "ExpressionScreen"),
    ("Reading guide", guide, None),
]
for title, rows, name in tables:
    sheet = book.create_sheet(title)
    for row in rows:
        sheet.append(row)
    sheet.freeze_panes = "A2"
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="183658")
    for column in sheet.columns:
        width = max(len(str(c.value)) for c in column if c.value is not None) if any(c.value is not None for c in column) else 12
        sheet.column_dimensions[column[0].column_letter].width = min(55, max(12, width + 2))
    if name:
        table = Table(displayName=name, ref=sheet.dimensions)
        table.tableStyleInfo = TableStyleInfo(name="TableStyleLight9", showRowStripes=True)
        sheet.add_table(table)
    if title == "Expression screen":
        for cells in list(sheet.rows)[1:]:
            for idx in (7, 9):
                cells[idx].number_format = "0.00%"
    if title == "Reading guide":
        sheet.column_dimensions["B"].width = 95
        for row in sheet.rows:
            row[1].alignment = Alignment(wrap_text=True)
            sheet.row_dimensions[row[1].row].height = 32
book.save(HERE / "hlca-pair-results.xlsx")
