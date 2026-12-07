"""Fill the reference Table 1 layout with statistics from the selected JLN fits."""
from pathlib import Path
from settings import HERE, read_results

specs = ("R0_reference", "R1_dataset", "R2_quality", "R4_log_cftr",
         "R5_state", "S0_smoking_reference", "S1_smoking_adjusted")
labels = ["Primary (sex and region)", "Add dataset indicators", "Add cell-quality covariates",
          r"Use $\log(1+\mathrm{CFTR\ rate})$", "Add three expression PCs",
          "Reference", "Add smoking indicators"]
table = Path(__file__).with_name("at2-template.tex").read_text()
selected = [r for r in read_results("results_long_686.csv") if r["arm"] == "v041_selected"]
for i, (spec, label) in enumerate(zip(specs, labels)):
    rows = [r for r in selected if r["specification_id"] == spec]
    assert len(rows) == 49
    available = [r for r in rows if r["available"] == "TRUE"]
    discoveries = sum(float(r["q_global49"]) < .05 for r in available)
    focus = {r["gene"]: r for r in rows if r["cell_type"] == "pulmonary alveolar type 2 cell"}
    values = []
    for gene in ("SLC26A9", "SLC6A14"):
        r = focus[gene]
        if r["available"] != "TRUE":
            values.append(r"\textit{Unavailable}")
            continue
        beta, lo, hi = (float(r[c]) for c in ("beta", "ci_lower", "ci_upper"))
        q = float(r["q_global49"])
        marker = "^{a}" if q >= .05 else ""
        assert bool(marker) == (spec == "R5_state" and gene == "SLC26A9")
        if marker:
            table = table.replace("@@AT2Q@@", f"{q:.3f}")
        values.append(rf"${beta:.2f}\;[{lo:.2f},\,{hi:.2f}]{marker}$")
    row = " & ".join([label, *values, f"{discoveries}/{len(available)}"])
    table = table.replace(f"@@ROW{i}@@", row + r" \\")
assert "@@" not in table
(HERE / "hlca-at2.tex").write_text(table)
