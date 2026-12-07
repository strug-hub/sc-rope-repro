from copy import copy
from pypdf.generic import ContentStream, DecodedStreamObject, FloatObject, NameObject
ROLES = {
    "162422":"value", "203C3B":"ink", "233C38":"ink", "223C39":"ink",
    "244B46":"label", "006B60":"label", "44554F":"muted", "465953":"muted",
    "A5B9B1":"rule", "D3DBD7":"grid","D5DEDC":"grid","52665E":"nominal",
    "00776A":"jln","006F65":"jln","09675E":"jln",
    "624977":"pgmm","334657":"nebula","344D5D":"nebula","A64A18":"edger",
    "485463":"model","185853":"time","FFFFFF":"white",
}
PALETTES = [
    ("Evergreen", "Current palette", dict(jln="006F65",pgmm="624977",nebula="334657",edger="A64A18",ink="233C38",time="185853")),
    ("Graphite & teal", "Neutral headings and shading, teal for donor-robust JLN", dict(
        ink="292D31", value="141719", muted="53565A", label="383D40", rule="BDBEC0",
        grid="DDDDDF", nominal="616366", jln="006F65", pgmm="695378", nebula="454A50",
        edger="965322", model="4D5257", time="41474B", white="FFFFFF",
        dark="43474A", light="FAFAFA")),
    ("Navy & copper", "Navy headings and shading, copper for donor-robust JLN", dict(
        ink="183658", value="101B2A", muted="47596A", label="1B3B5F", rule="B1BFCB",
        grid="DCE3EA", nominal="586674", jln="A74722", pgmm="60527E", nebula="414955",
        edger="2E608B", model="394D64", time="304961", white="FFFFFF",
        dark="1F4465", light="FAFCFF")),
]

def linear(v):
    return v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4

def rgb(code):
    return [int(code[k:k+2],16)/255 for k in (0,2,4)]

def luminance(components):
    return sum(weight*linear(v) for weight,v in zip((.2126,.7152,.0722),components))

def shade_at_lightness(original, palette):
    """Keep the empirical rate's original luminance in each alternative hue."""
    target=luminance(rgb(original))
    dark,light=rgb(palette["dark"]),rgb(palette["light"])
    assert luminance(dark)<=target<=luminance(light)
    lo,hi=0.,1.
    for _ in range(24):
        t=(lo+hi)/2
        shade=[a+t*(b-a) for a,b in zip(dark,light)]
        if luminance(shade)<target:
            lo=t
        else:
            hi=t
    assert abs(target-luminance(shade))<.00001
    return shade

def render_palette(reader, index, is_matrix):
    page=copy(reader.pages[0])
    if index==0:
        return page
    palette=PALETTES[index][2]
    assert not page["/Resources"].get("/XObject")
    content=ContentStream(page["/Contents"],reader)
    all_ops=[]
    for values,op in content.operations:
        if op in (b"rg",b"RG"):
            key="".join(f"{round(float(v)*255):02X}" for v in values)
            if key in ROLES:
                result=rgb(palette[ROLES[key]])
            else:
                assert is_matrix and op==b"rg", key
                result=shade_at_lightness(key,palette)
            values=[FloatObject(v) for v in result]
        all_ops.append((values,op))
    content.operations=all_ops
    stream=DecodedStreamObject()
    stream.set_data(content.get_data())
    page[NameObject("/Contents")]=stream
    return page

