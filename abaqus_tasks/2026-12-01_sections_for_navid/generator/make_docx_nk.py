"""One Word file per section in the exact format of Navid's omega Word file:
his package (styles, theme, page set-up) with a new sketch and new tables in his
table style (TableGrid, centred, orange Cambria Math symbols, yellow material headers)."""
import os, re, shutil, zipfile, struct
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "navid_template.docx")          # Navid's file (Omega_stringer_FEM_1.docx)
OUT = os.path.join(HERE, "out_docx_nk")
os.makedirs(OUT, exist_ok=True)

ORANGE = '<w:color w:val="E36C0A" w:themeColor="accent6" w:themeShade="BF"/>'
CM = '<w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/>'
PPR = '<w:pPr><w:tabs><w:tab w:val="left" w:pos="1431"/></w:tabs><w:jc w:val="center"/></w:pPr>'


def mrun(t, color=True):
    return '<m:r><w:rPr>%s%s</w:rPr><m:t>%s</m:t></m:r>' % (CM, ORANGE if color else "", escape(t))


def math(sym, sub=None, color=True, para=True):
    if sub is None:
        inner = mrun(sym, color)
    else:
        inner = ('<m:sSub><m:sSubPr><m:ctrlPr><w:rPr>%s<w:i/>%s</w:rPr></m:ctrlPr></m:sSubPr>'
                 '<m:e>%s</m:e><m:sub>%s</m:sub></m:sSub>') % (CM, ORANGE if color else "", mrun(sym, color), mrun(sub, color))
    om = '<m:oMath>%s</m:oMath>' % inner
    return '<m:oMathPara>%s</m:oMathPara>' % om if para else om


def text(t, orange=False):
    rpr = '<w:rPr>%s</w:rPr>' % ORANGE if orange else ''
    return '<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>' % (rpr, escape(t))


def tc(w, content, span=None, fill=None):
    extra = ('<w:gridSpan w:val="%d"/>' % span if span else '') + \
            ('<w:shd w:val="clear" w:color="auto" w:fill="%s"/>' % fill if fill else '')
    return '<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/>%s</w:tcPr><w:p>%s%s</w:p></w:tc>' % (w, extra, PPR, content)


def tbl(widths, rows):
    grid = ''.join('<w:gridCol w:w="%d"/>' % w for w in widths)
    return ('<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="0" w:type="auto"/><w:jc w:val="center"/>'
            '<w:tblLook w:val="04A0" w:firstRow="1" w:lastRow="0" w:firstColumn="1" w:lastColumn="0" w:noHBand="0" w:noVBand="1"/>'
            '</w:tblPr><w:tblGrid>%s</w:tblGrid>%s</w:tbl>') % (grid, ''.join(
                '<w:tr><w:trPr><w:jc w:val="center"/></w:trPr>%s</w:tr>' % r for r in rows))


def empty():
    return '<w:p>%s</w:p>' % PPR


def png_size(p):
    with open(p, "rb") as f:
        d = f.read(24)
    return struct.unpack(">II", d[16:24])


def image_para(png, width_in):
    w, h = png_size(png)
    cx = int(width_in * 914400); cy = int(cx * h / w)
    return ('<w:p>%s<w:r><w:rPr><w:noProof/></w:rPr><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0">'
            '<wp:extent cx="%d" cy="%d"/><wp:effectExtent l="0" t="0" r="0" b="0"/><wp:docPr id="22" name="Picture"/>'
            '<wp:cNvGraphicFramePr/><a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
            '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            '<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:nvPicPr>'
            '<pic:cNvPr id="23" name="Picture"/><pic:cNvPicPr><a:picLocks noChangeAspect="1" noChangeArrowheads="1"/></pic:cNvPicPr></pic:nvPicPr>'
            '<pic:blipFill><a:blip r:embed="rId4"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            '<pic:spPr bwMode="auto"><a:xfrm><a:off x="0" y="0"/><a:ext cx="%d" cy="%d"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom>'
            '<a:noFill/><a:ln w="9525"><a:noFill/><a:headEnd/><a:tailEnd/></a:ln></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>'
            ) % (PPR, cx, cy, cx, cy)


LAY = "[45/−45/−45/45]"
CFRP = [("E", "1", "171400 MPa"), ("E", "2", "9080 MPa"), ("G", "12", "5290 MPa"),
        ("G", "13", "5290 MPa"), ("G", "23", "2645 MPa"), ("ν", "12", "0.32")]
COLS = dict(
    C=("C-section column", [(("h",), "50 mm"), (("b",), "20 mm")], 6.2),
    T=("T-section column", [(("h",), "50 mm"), (("b",), "20 mm")], 6.2),
    I=("I-section column", [(("h",), "50 mm"), (("b",), "20 mm")], 6.2),
    Z=("Z-section column", [(("h",), "50 mm"), (("b",), "20 mm")], 6.2),
    RHS=("rectangular hollow section (RHS) column", [(("H",), "50 mm"), (("B",), "20 mm")], 6.2),
    L=("L-section (angle) column", [(("a",), "20 mm"), (("b",), "50 mm")], 6.2),
    HAT=("single top-hat stiffener on a base plate (column)", [(("a",), "50 mm"), (("b",), "100 mm"), (("a", "1"), "20 mm"), (("a", "2"), "30 mm")], 6.2),
    DHAT=("double top-hat stiffener on a base plate (column)", [(("a",), "50 mm"), (("b",), "100 mm"), (("a", "1"), "20 mm"), (("a", "2"), "30 mm")], 6.2),
)
FILES = dict(C="C_section", T="T_section", I="I_section", Z="Z_section", RHS="RHS_section",
             L="L_section", HAT="Single_hat", DHAT="Double_hat")

tpl = zipfile.ZipFile(TEMPLATE)
doc0 = tpl.read("word/document.xml").decode("utf-8")
root_open = doc0[:doc0.index("<w:body>")]
sect = re.search(r"<w:sectPr.*?</w:sectPr>", doc0).group(0)

for key, (name, geo, width_in) in COLS.items():
    hat = key in ("HAT", "DHAT")
    right = ([("Thickness of stiffener", "1 mm"), ("Thickness of base plate", "1 mm")] if hat
             else [("Thickness of wall", "1 mm")])
    right += [("Length of column (L)", "500 mm"), ("End conditions", "SS, CC, CS")]
    n = max(len(geo), len(right))
    rows = []
    for i in range(n):
        g = geo[i] if i < len(geo) else None
        r = right[i] if i < len(right) else None
        rows.append(tc(828, math(*g[0]) if g else '') + tc(1710, text(g[1]) if g else '') +
                    tc(2754, text(r[0], orange=True) if r else '') + tc(2502, text(r[1]) if r else ''))
    geo_tbl = tbl([828, 1710, 2754, 2502], rows)

    lay_rows = ([("Layup of stiffener", LAY), ("Layup of base plate", LAY)] if hat else [("Layup", LAY)])
    lay_rows += [("Ply thickness", "0.25 mm")]
    orows = [tc(8901, text("Orthotropic (CFRP)"), span=4, fill="FFFF00")]
    for i, (s, sub, v) in enumerate(CFRP):
        lr = lay_rows[i] if i < len(lay_rows) else None
        if lr and lr[1] == LAY:
            c4 = '<w:p>' if False else math(LAY, color=False, para=False) + text(" in degree")
        else:
            c4 = text(lr[1]) if lr else ''
        orows.append(tc(828, math(s, sub)) + tc(1710, text(v)) + tc(1764, text(lr[0]) if lr else '') + tc(4599, c4))
    ortho_tbl = tbl([828, 1710, 1764, 4599], orows)

    irows = [tc(2538, text("Isotropic"), span=2, fill="FFFF00"),
             tc(828, math("E")) + tc(1710, text("200000 MPa")),
             tc(828, math("ν")) + tc(1710, text("0.3"))]
    iso_tbl = tbl([828, 1710], irows)

    prompt = ("The attached Python files model a thin-walled %s in ABAQUS 2017, one file for each end condition "
              "(SS, CC and CS). Assume the material is Isotropic/Orthotropic and update the geometry and material "
              "properties regarding the attached WORD file. At the end return the updated Python files to me." % name)
    body = (image_para(os.path.join(HERE, "figs_pro", key + ".png"), width_in) + geo_tbl + empty() + ortho_tbl + empty()
            + iso_tbl + empty() + empty()
            + '<w:p><w:pPr><w:tabs><w:tab w:val="left" w:pos="1431"/></w:tabs><w:jc w:val="both"/></w:pPr>%s</w:p>' % text(prompt)
            + sect)
    xml = root_open + "<w:body>" + body + "</w:body></w:document>"

    out = os.path.join(OUT, FILES[key] + "_parameters.docx")
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for it in tpl.infolist():
            if it.filename == "word/document.xml":
                z.writestr(it.filename, xml)
            elif it.filename == "word/media/image1.png":
                z.write(os.path.join(HERE, "figs_pro", key + ".png"), it.filename)
            else:
                z.writestr(it.filename, tpl.read(it.filename))
    print("written", os.path.basename(out))
