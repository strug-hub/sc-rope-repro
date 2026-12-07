FULL_FIGURE_ROLES = {
    "183D38":"ink", "214B43":"label", "435650":"muted", "525C55":"nominal",
    "8D9D93":"axis", "94AAA0":"rule", "9C542B":"edger", "264F72":"model",
    "AEBFB5":"rule", "B0C5BA":"rule", "C2D1C9":"soft_rule", "DCE4DF":"grid",
    "EDF4F1":"band", "D5DED9":"pair",
}
EXTRA = (
    dict(axis="8D9094",soft_rule="D0D1D3",band="F2F2F2",pair="D9DADC"),
    dict(axis="8999A8",soft_rule="C9D4DE",band="EFF3F7",pair="D7E0E8"),
)

def color_codes(page):
    return {"".join(f"{round(float(v)*255):02X}" for v in values)
            for values,op in page.get_contents().operations if op in (b"rg",b"RG")}

def drawing_commands(page):
    return [(values,op) for values,op in page.get_contents().operations if op not in (b"rg",b"RG")]

