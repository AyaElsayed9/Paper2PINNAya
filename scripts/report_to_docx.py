"""Convert the progress report (LaTeX) to Word with pandoc, keeping LaTeX's numbering.

Equation, figure, table and section numbers are taken from report.aux (equations without a label are counted in
order and checked against the labelled ones), written into the text, and \\eqref, \\ref and \\cite are replaced by
their numbers. PDF figures and the TikZ flowchart are converted to PNG.
Usage: python3 scripts/report_to_docx.py   (writes reports/gamm2027_report/Paper2_progress_report_Elsayed.docx)
"""
import re, shutil, subprocess
from pathlib import Path

SRC = Path("reports/gamm2027_report/latex")
OUT = Path("reports/gamm2027_report/Paper2_progress_report_Elsayed.docx")
W = Path("/tmp/report_docx"); shutil.rmtree(W, ignore_errors=True); W.mkdir(parents=True)


# ======================================================================================================
# Word styles and layout as in the PDF: Palatino 11 pt, A4 with the same margins, headings, captions,
# booktabs-like tables, footer with name and page number, equation numbers at the right margin.
import zipfile
from lxml import etree
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
      "m": "http://schemas.openxmlformats.org/officeDocument/2006/math",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
WN = "{%s}" % NS["w"]
FONT = "Palatino Linotype"; INK = "1B2733"; MUTED = "5B6675"
TEXTW = 11906 - 2 * 1361          # text width in twips (A4, 24 mm margins)

def E(tag, **attrs):
    el = etree.Element(WN + tag)
    for k, v in attrs.items():
        el.set(WN + k, str(v))
    return el

def child(parent, tag, first=False):
    el = parent.find("w:" + tag, NS)
    if el is None:
        el = E(tag)
        if first: parent.insert(0, el)
        else: parent.append(el)
    return el

ORDER_P = ["pStyle", "keepNext", "keepLines", "pageBreakBefore", "widowControl", "numPr", "pBdr", "shd", "tabs",
           "spacing", "ind", "jc", "outlineLvl", "rPr"]
ORDER_R = ["rFonts", "b", "bCs", "i", "iCs", "color", "sz", "szCs", "u"]

def put(parent, el, order):
    old = parent.find("w:" + etree.QName(el).localname, NS)
    if old is not None: parent.remove(old)
    name = etree.QName(el).localname; idx = order.index(name) if name in order else len(order)
    for i, c in enumerate(parent):
        cn = etree.QName(c).localname
        if cn in order and order.index(cn) > idx:
            parent.insert(i, el); return el
    parent.append(el); return el

def set_rpr(rpr, size=None, bold=None, italic=None, color=None, font=True):
    if font: put(rpr, E("rFonts", ascii=FONT, hAnsi=FONT, cs=FONT, eastAsia=FONT), ORDER_R)
    if bold is not None:
        b = put(rpr, E("b"), ORDER_R)
        if not bold: b.set(WN + "val", "0")
    if italic is not None:
        it = put(rpr, E("i"), ORDER_R)
        if not italic: it.set(WN + "val", "0")
    if color: put(rpr, E("color", val=color), ORDER_R)
    if size: put(rpr, E("sz", val=size), ORDER_R); put(rpr, E("szCs", val=size), ORDER_R)

def build_reference(W):
    ref = W / "ref.docx"
    with open(ref, "wb") as f:
        f.write(subprocess.run(["pandoc", "--print-default-data-file", "reference.docx"], capture_output=True, check=True).stdout)
    z = zipfile.ZipFile(ref); files = {n: z.read(n) for n in z.namelist()}; z.close()
    st = etree.fromstring(files["word/styles.xml"])
    for rf in st.iter(WN + "rFonts"):
        rf.getparent().remove(rf)
    rd = st.find("w:docDefaults/w:rPrDefault/w:rPr", NS); set_rpr(rd, size=22)
    def style(sid, size=None, bold=None, italic=None, color=None, jc=None, before=None, after=None, first=None,
              left=None, right=None, keep=None, line=None):
        sty = st.find(f"w:style[@w:styleId='{sid}']", NS)
        if sty is None: return
        ppr = child(sty, "pPr"); rpr = child(sty, "rPr")
        set_rpr(rpr, size, bold, italic, color)
        if jc: put(ppr, E("jc", val=jc), ORDER_P)
        if before is not None or after is not None:
            sp = put(ppr, E("spacing"), ORDER_P)
            if before is not None: sp.set(WN + "before", str(before))
            if after is not None: sp.set(WN + "after", str(after))
            if line: sp.set(WN + "line", str(line)); sp.set(WN + "lineRule", "auto")
        if first is not None or left is not None:
            ind = put(ppr, E("ind"), ORDER_P)
            if first is not None: ind.set(WN + "firstLine", str(first))
            if left is not None: ind.set(WN + "left", str(left)); ind.set(WN + "right", str(right or 0))
        if keep: put(ppr, E("keepNext"), ORDER_P)
        # pandoc's style sheets put rPr before pPr in some styles; keep pPr first
        sty.remove(ppr); sty.insert(list(sty).index(rpr), ppr)
    style("Normal", size=22, color="000000")
    style("BodyText", jc="both", before=0, after=60, first=340, line=252)
    style("FirstParagraph", jc="both", before=0, after=60, first=0, line=252)
    style("Compact", before=0, after=0, line=240)
    style("Title", size=34, bold=True, color=INK, jc="center", before=60, after=200)
    style("Subtitle", size=20, italic=False, color=MUTED, jc="center", before=0, after=200)
    style("Author", size=24, jc="center", before=0, after=40)
    style("Date", size=20, color=MUTED, jc="center", before=0, after=240)
    style("AbstractTitle", size=20, bold=True, color=INK, jc="center", before=120, after=60)
    style("Abstract", size=20, jc="both", before=0, after=120, left=567, right=567)
    style("Heading1", size=29, bold=True, italic=False, color=INK, jc="left", before=320, after=120, keep=True)
    style("Heading2", size=24, bold=True, italic=False, color=INK, jc="left", before=220, after=80, keep=True)
    style("Heading3", size=22, bold=True, italic=False, color=INK, jc="left", before=160, after=60, keep=True)
    style("Caption", size=20, italic=False, jc="both", before=60, after=160)
    style("ImageCaption", size=20, italic=False, jc="both", before=60, after=160)
    style("TableCaption", size=20, italic=False, jc="both", before=160, after=60, keep=True)
    style("Figure", jc="center")
    style("CaptionedFigure", jc="center", keep=True)
    hl = st.find("w:style[@w:styleId='Hyperlink']/w:rPr", NS)
    if hl is not None:
        for c in list(hl): hl.remove(c)
        put(hl, E("color", val="000000"), ORDER_R)
    files["word/styles.xml"] = etree.tostring(st, xml_declaration=True, encoding="UTF-8", standalone=True)
    doc = etree.fromstring(files["word/document.xml"])
    sect = doc.find(".//w:sectPr", NS)
    for c in list(sect): sect.remove(c)
    sect.append(E("pgSz", w=11906, h=16838))
    sect.append(E("pgMar", top=1247, right=1361, bottom=1474, left=1361, header=708, footer=794, gutter=0))
    files["word/document.xml"] = etree.tostring(doc, xml_declaration=True, encoding="UTF-8", standalone=True)
    with zipfile.ZipFile(ref, "w", zipfile.ZIP_DEFLATED) as z:
        for n, d in files.items(): z.writestr(n, d)
    return ref

def run(text, size=None, bold=None, color=None):
    r = E("r"); rpr = child(r, "rPr"); set_rpr(rpr, size, bold, None, color)
    t = etree.SubElement(r, WN + "t"); t.text = text; t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    return r

def postprocess(raw, out):
    z = zipfile.ZipFile(raw); files = {n: z.read(n) for n in z.namelist()}; z.close()
    doc = etree.fromstring(files["word/document.xml"]); body = doc.find("w:body", NS)
    pstyle = lambda p: (p.find("w:pPr/w:pStyle", NS).get(WN + "val") if p.find("w:pPr/w:pStyle", NS) is not None else "")
    paras = body.findall("w:p", NS)
    # title block: top line first, title on two lines
    title = next(p for p in paras if pstyle(p) == "Title"); sub = next(p for p in paras if pstyle(p) == "Subtitle")
    body.remove(sub); body.insert(list(body).index(title), sub)
    for t in title.iter(WN + "t"):
        if "|" in t.text:
            a, b = t.text.split("|", 1); t.text = a
            r = t.getparent(); r2 = etree.fromstring(etree.tostring(r)); r2.find("w:t", NS).text = b
            br = E("br"); r.addnext(r2); r2.insert(1 if r2.find("w:rPr", NS) is not None else 0, br)
    # display equations with a number: a borderless table (equation centred, number at the right margin)
    neq = 0
    for p in list(body.iter(WN + "p")):
        for mp in p.findall("m:oMathPara", NS):
            mark = [r for r in mp.iter("{%s}r" % NS["m"]) if "".join(r.itertext()).startswith("EQNUM-")]
            if not mark: continue
            n = "".join(mark[0].itertext())[6:]
            for r in mark: r.getparent().remove(r)
            kids = list(p); i = kids.index(mp)
            ppr = p.find("w:pPr", NS)
            before = [k for k in kids[:i] if k is not ppr]; after = kids[i + 1:]
            parent = p.getparent(); pos = list(parent).index(p)
            new = []
            if before:
                pb = E("p")
                if ppr is not None: pb.append(etree.fromstring(etree.tostring(ppr)))
                for k in before: pb.append(k)
                new.append(pb)
            tbl = E("tbl"); tp = child(tbl, "tblPr")
            tp.append(E("tblW", w=TEXTW, type="dxa")); tp.append(E("jc", val="center"))
            lay = E("tblLayout", type="fixed"); tp.append(lay)
            cm = E("tblCellMar"); cm.append(E("left", w=0, type="dxa")); cm.append(E("right", w=0, type="dxa")); tp.append(cm)
            nb = E("tblBorders")
            for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
                nb.append(E(side, val="nil"))
            tp.append(nb)
            tp.append(E("tblLook", val="0000", firstRow=0, lastRow=0, firstColumn=0, lastColumn=0, noHBand=1, noVBand=1))
            grid = child(tbl, "tblGrid"); wid = [700, TEXTW - 1400, 700]
            for w_ in wid: grid.append(E("gridCol", w=w_))
            tr = E("tr"); tbl.append(tr)
            for ci, w_ in enumerate(wid):
                tc = E("tc"); tcp = child(tc, "tcPr"); tcp.append(E("tcW", w=w_, type="dxa"))
                cb = E("tcBorders")
                for side in ("top", "left", "bottom", "right"):
                    cb.append(E(side, val="nil"))
                tcp.append(cb); tcp.append(E("vAlign", val="center"))
                pp = E("p"); pr = child(pp, "pPr")
                put(pr, E("spacing", before=60, after=60), ORDER_P)
                put(pr, E("jc", val=["left", "center", "right"][ci]), ORDER_P)
                if ci == 1: pp.append(mp)
                if ci == 2: pp.append(run("(" + n + ")"))
                tc.append(pp); tr.append(tc)
            new.append(tbl)
            if after:
                pa = E("p"); pr = child(pa, "pPr"); put(pr, E("pStyle", val="FirstParagraph"), ORDER_P)
                for k in after: pa.append(k)
                if "".join(pa.itertext()).strip(): new.append(pa)
            parent.remove(p)
            for k, el in enumerate(new): parent.insert(pos + k, el)
            neq += 1
            break
    # captions: bold "Figure n." / "Table n."
    for p in body.iter(WN + "p"):
        if pstyle(p) not in ("ImageCaption", "TableCaption", "Caption"): continue
        t = p.find(".//w:t", NS)
        m = re.match(r"((Figure|Table) \d+\.)(.*)", t.text or "", flags=re.S) if t is not None else None
        if not m: continue
        t.text = m.group(3); t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        r = t.getparent(); lab = etree.fromstring(etree.tostring(r)); lab.find("w:t", NS).text = m.group(1)
        set_rpr(child(lab, "rPr", first=True), bold=True, font=False); r.addprevious(lab)
    # tables (not the equation tables): rules at top and bottom and under the header, text 10 pt
    for tbl in body.iter(WN + "tbl"):
        if tbl.find(".//m:oMathPara", NS) is not None and len(tbl.findall(".//w:tr", NS)) == 1: continue
        tp = child(tbl, "tblPr", first=True)
        old = tp.find("w:tblBorders", NS)
        if old is not None: tp.remove(old)
        bd = E("tblBorders")
        for side, sz in (("top", 12), ("left", 0), ("bottom", 12), ("right", 0), ("insideH", 0), ("insideV", 0)):
            bd.append(E(side, val="single" if sz else "nil", sz=sz or 0, space=0, color="000000"))
        tp.append(bd)
        rows = tbl.findall("w:tr", NS)
        if rows:
            for tc in rows[0].findall("w:tc", NS):
                tcp = child(tc, "tcPr", first=True); tb = child(tcp, "tcBorders")
                tb.append(E("bottom", val="single", sz=6, space=0, color="000000"))
        for r_ in tbl.iter(WN + "r"):
            if r_.getparent().tag == WN + "p":
                set_rpr(child(r_, "rPr", first=True), size=20, font=False)
        for cp in tbl.iter(WN + "p"):
            pr = child(cp, "pPr", first=True)
            put(pr, E("spacing", before=20, after=20, line=240, lineRule="auto"), ORDER_P)
            put(pr, E("ind", firstLine=0, left=0), ORDER_P)
            if pr.find("w:jc", NS) is None or pr.find("w:jc", NS).get(WN + "val") == "both":
                put(pr, E("jc", val="left"), ORDER_P)
    # references: hanging indent, 10 pt
    inref = False
    for p in body.findall("w:p", NS):
        txt = "".join(p.itertext())
        if pstyle(p).startswith("Heading") : inref = txt.strip().endswith("References")
        elif inref and re.match(r"\[\d+\]", txt):
            pr = child(p, "pPr", first=True)
            put(pr, E("ind", left=454, hanging=454), ORDER_P); put(pr, E("jc", val="left"), ORDER_P)
            put(pr, E("spacing", before=0, after=40), ORDER_P)
            for r_ in p.iter(WN + "r"): set_rpr(child(r_, "rPr", first=True), size=20, font=False)
    # element order required by the Word schema
    TBLPR = ["tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize", "tblStyleColBandSize", "tblW", "jc",
             "tblCellSpacing", "tblInd", "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook", "tblCaption", "tblDescription"]
    TCPR = ["cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd", "noWrap", "tcMar", "textDirection",
            "tcFitText", "vAlign", "hideMark"]
    for tag, order in (("tblPr", TBLPR), ("tcPr", TCPR)):
        for el in body.iter(WN + tag):
            kids = sorted(list(el), key=lambda c: order.index(etree.QName(c).localname) if etree.QName(c).localname in order else 99)
            for c in kids: el.remove(c)
            for c in kids: el.append(c)
    MN = "{%s}" % NS["m"]
    for rp in doc.iter(MN + "rPr"):
        kids = list(rp); names = [etree.QName(c).localname for c in kids]
        if "nor" in names:
            kids = [c for c in kids if etree.QName(c).localname not in ("scr", "sty")]
        order = ["lit", "nor", "scr", "sty", "brk", "aln"]
        kids = sorted(kids, key=lambda c: order.index(etree.QName(c).localname) if etree.QName(c).localname in order else 9)
        for c in list(rp): rp.remove(c)
        for c in kids: rp.append(c)
    for dp in doc.iter(MN + "dPr"):
        order = ["begChr", "sepChr", "endChr", "grow", "shp", "ctrlPr"]
        kids = sorted(list(dp), key=lambda c: order.index(etree.QName(c).localname) if etree.QName(c).localname in order else 9)
        for c in kids: dp.remove(c)
        for c in kids: dp.append(c)
    for mc in doc.iter(MN + "mcPr"):
        order = ["count", "mcJc", "ctrlPr"]
        kids = sorted(list(mc), key=lambda c: order.index(etree.QName(c).localname) if etree.QName(c).localname in order else 9)
        for c in kids: mc.remove(c)
        for c in kids: mc.append(c)
    num = etree.fromstring(files["word/numbering.xml"])
    for ns_ in num.iter(WN + "nsid"):
        v = ns_.get(WN + "val"); ns_.set(WN + "val", v.rjust(8, "0")[-8:])
    files["word/numbering.xml"] = etree.tostring(num, xml_declaration=True, encoding="UTF-8", standalone=True)
    sty = etree.fromstring(files["word/styles.xml"])
    TCPR_S = ["cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd", "noWrap", "tcMar", "textDirection",
              "tcFitText", "vAlign", "hideMark"]
    for el in sty.iter(WN + "tcPr"):
        kids = sorted(list(el), key=lambda c: TCPR_S.index(etree.QName(c).localname) if etree.QName(c).localname in TCPR_S else 99)
        for c in kids: el.remove(c)
        for c in kids: el.append(c)
    files["word/styles.xml"] = etree.tostring(sty, xml_declaration=True, encoding="UTF-8", standalone=True)
    stg = etree.fromstring(files["word/settings.xml"])
    for zm in stg.findall("w:zoom", NS): stg.remove(zm)
    SET = ("writeProtection view zoom removePersonalInformation removeDateAndTime doNotDisplayPageBoundaries "
           "displayBackgroundShape printPostScriptOverText printFractionalCharacterWidth printFormsData embedTrueTypeFonts "
           "embedSystemFonts saveSubsetFonts saveFormsData mirrorMargins alignBordersAndEdges bordersDoNotSurroundHeader "
           "bordersDoNotSurroundFooter gutterAtTop hideSpellingErrors hideGrammaticalErrors activeWritingStyle proofState "
           "formsDesign attachedTemplate linkStyles stylePaneFormatFilter stylePaneSortMethod documentType mailMerge "
           "revisionView trackRevisions doNotTrackMoves doNotTrackFormatting documentProtection autoFormatOverride "
           "styleLockTheme styleLockQFSet defaultTabStop autoHyphenation consecutiveHyphenLimit hyphenationZone "
           "doNotHyphenateCaps showEnvelope summaryLength clickAndTypeStyle defaultTableStyle evenAndOddHeaders "
           "bookFoldRevPrinting bookFoldPrinting bookFoldPrintingSheets drawingGridHorizontalSpacing "
           "drawingGridVerticalSpacing displayHorizontalDrawingGridEvery displayVerticalDrawingGridEvery "
           "doNotUseMarginsForDrawingGridOrigin drawingGridHorizontalOrigin drawingGridVerticalOrigin doNotShadeFormData "
           "noPunctuationKerning characterSpacingControl printTwoOnOne strictFirstAndLastChars noLineBreaksAfter "
           "noLineBreaksBefore savePreviewPicture doNotValidateAgainstSchema saveInvalidXml ignoreMixedContent "
           "alwaysShowPlaceholderText doNotDemarcateInvalidXml saveXmlDataOnly useXSLTWhenSaving saveThroughXslt "
           "showXMLTags alwaysMergeEmptyNamespace updateFields hdrShapeDefaults footnotePr endnotePr compat docVars rsids "
           "mathPr attachedSchema themeFontLang clrSchemeMapping doNotIncludeSubdocsInStats doNotAutoCompressPictures "
           "forceUpgrade captions readModeInkLockDown smartTagType schemaLibrary shapeDefaults doNotEmbedSmartTags "
           "decimalSymbol listSeparator").split()
    kids = sorted(list(stg), key=lambda c: SET.index(etree.QName(c).localname) if etree.QName(c).localname in SET else 999)
    for c in kids: stg.remove(c)
    for c in kids: stg.append(c)
    files["word/settings.xml"] = etree.tostring(stg, xml_declaration=True, encoding="UTF-8", standalone=True)
    # footer: name at the left, page number at the right
    ftr = etree.fromstring(f'<w:ftr xmlns:w="{NS["w"]}" xmlns:r="{NS["r"]}"><w:p><w:pPr><w:tabs><w:tab w:val="right" w:pos="{TEXTW}"/></w:tabs></w:pPr></w:p></w:ftr>')
    fp = ftr.find("w:p", NS)
    fp.append(run("A. M. Elsayed – Paper 2 progress report", size=17, color=MUTED))
    tabr = E("r"); tabr.append(E("tab")); fp.append(tabr)
    for kind in ("begin", None, "end"):
        r_ = E("r"); set_rpr(child(r_, "rPr"), size=17, color=MUTED)
        if kind: r_.append(E("fldChar", fldCharType=kind))
        else:
            it = etree.SubElement(r_, WN + "instrText"); it.text = " PAGE "
            it.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        fp.append(r_)
    files["word/footer1.xml"] = etree.tostring(ftr, xml_declaration=True, encoding="UTF-8", standalone=True)
    rels = etree.fromstring(files["word/_rels/document.xml.rels"])
    rel = etree.SubElement(rels, "{http://schemas.openxmlformats.org/package/2006/relationships}Relationship")
    rel.set("Id", "rIdFooterAya"); rel.set("Target", "footer1.xml")
    rel.set("Type", "http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer")
    files["word/_rels/document.xml.rels"] = etree.tostring(rels, xml_declaration=True, encoding="UTF-8", standalone=True)
    ct = files["[Content_Types].xml"].decode()
    ct = ct.replace("</Types>", '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/></Types>')
    if 'Extension="png"' not in ct:
        ct = ct.replace("<Default ", '<Default Extension="png" ContentType="image/png"/><Default ', 1)
    files["[Content_Types].xml"] = ct.encode()
    sect = body.find("w:sectPr", NS)
    fr = E("footerReference", type="default"); fr.set("{%s}id" % NS["r"], "rIdFooterAya"); sect.insert(0, fr)
    files["word/document.xml"] = etree.tostring(doc, xml_declaration=True, encoding="UTF-8", standalone=True)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for n, d in files.items():
            if not n.endswith("/"): z.writestr(n, d)
    print("numbered display equations moved to the right margin:", neq)

tex = (SRC / "report.tex").read_text()
aux = (SRC / "report.aux").read_text()
lab = {m.group(1): m.group(2) for m in re.finditer(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux)}

preamble, body = tex.split("\\begin{document}", 1)
body = body.split("\\end{document}", 1)[0]
macros = "\n".join(l for l in preamble.splitlines() if l.startswith("\\newcommand"))

# ---- figures: PDF -> PNG, flowchart (TikZ) -> PNG
for f in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", body):
    p = SRC / f
    if p.suffix == ".pdf":
        subprocess.run(["pdftoppm", "-png", "-r", "220", "-singlefile", str(p), str(W / p.stem)], check=True)
    else:
        shutil.copy(p, W / p.name)
body = re.sub(r"\\includegraphics(\[[^\]]*\])?\{([^}]*)\.pdf\}", r"\\includegraphics\1{\2.png}", body)
colors = "\n".join(l for l in preamble.splitlines() if "definecolor" in l or "usetikzlibrary" in l)
(W / "flow.tex").write_text("\\documentclass[border=4pt]{standalone}\n\\usepackage[T1]{fontenc}\\usepackage{mathpazo}"
                            "\\usepackage[scaled=0.9]{helvet}\\usepackage{amsmath,amssymb}\\usepackage{tikz}\\usepackage{xcolor}\n"
                            + colors + "\n" + macros + "\n\\begin{document}\\input{" + str((SRC / "flowchart.tex").resolve())
                            + "}\\end{document}\n")
subprocess.run(["pdflatex", "-interaction=nonstopmode", "flow.tex"], cwd=W, stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm", "-png", "-r", "220", "-singlefile", "flow.pdf", "flowchart"], cwd=W, check=True)
body = re.sub(r"\\resizebox\{\\textwidth\}\{!\}\{\\input\{flowchart\.tex\}\}", r"\\includegraphics[width=\\textwidth]{flowchart.png}", body)

# ---- math commands that pandoc cannot read
for a, b in (("\\Bigl", "\\left"), ("\\Bigr", "\\right"), ("\\bigl", "\\left"), ("\\bigr", "\\right")):
    body = body.replace(a, b)

# ---- run-in paragraph headings, unnumbered as in the PDF
body = re.sub(r"\\paragraph\{([^}]*)\}\s*", lambda m: "\\textbf{" + m.group(1) + ".} ", body)

# ---- equation numbers: a marker \text{EQNUM-n} at the end of each display, moved to a right tab stop later
count = 0
def number_env(m):
    global count
    env, content = m.group(1), m.group(2)
    rows = re.split(r"\\\\", content) if env == "align" else [content]
    nums = []
    for r in rows:
        if env == "align" and "\\nonumber" in r:
            nums.append(None); continue
        count += 1; nums.append(str(count))
        for l in re.findall(r"\\label\{([^}]*)\}", r):
            assert lab[l] == str(count), (l, lab[l], count)
    rows = [re.sub(r"\\label\{[^}]*\}", "", r).replace("\\nonumber", "").rstrip() for r in rows]
    real = [n for n in nums if n]
    if len(real) == 1:
        return "\\begin{" + env + "}" + "\\\\".join(rows) + "\\text{EQNUM-" + real[0] + "}\\end{" + env + "}"
    return "\\begin{" + env + "}" + "\\\\".join(r + ("\\qquad(" + n + ")" if n else "") for r, n in zip(rows, nums)) + "\\end{" + env + "}"
body = re.sub(r"\\begin\{(equation|align)\}(.*?)\\end\{\1\}", number_env, body, flags=re.S)

# ---- figure / table captions
def cap(kind, word):
    def f(m):
        block = m.group(0)
        l = re.search(r"\\label\{([^}]*)\}", block)
        n = lab[l.group(1)] if l else "?"
        return block.replace("\\caption{", "\\caption{" + word + " " + n + ". ", 1)
    return f
body = re.sub(r"\\begin\{figure\}.*?\\end\{figure\}", cap("figure", "Figure"), body, flags=re.S)
body = re.sub(r"\\begin\{table\}.*?\\end\{table\}", cap("table", "Table"), body, flags=re.S)

# ---- references to labels
body = re.sub(r"\\eqref\{([^}]*)\}", lambda m: "(" + lab[m.group(1)] + ")", body)
body = re.sub(r"~?\\ref\{([^}]*)\}", lambda m: "\u00a0" + lab[m.group(1)], body)

# ---- bibliography: numbers in order of \bibitem
bib = body[body.index("\\begin{thebibliography}"):body.index("\\end{thebibliography}") + len("\\end{thebibliography}")]
items = re.findall(r"\\bibitem\{([^}]*)\}(.*?)(?=\\bibitem\{|\\end\{thebibliography\})", bib, flags=re.S)
num = {k: i + 1 for i, (k, _) in enumerate(items)}
body = re.sub(r"\\cite\{([^}]*)\}", lambda m: "[" + ", ".join(str(num[k.strip()]) for k in m.group(1).split(",")) + "]", body)
refs = "\\section*{References}\n" + "\n\n".join("[" + str(num[k]) + "] " + t.strip() for k, t in items)
body = body.replace(bib, refs)

# ---- title block -> pandoc metadata (re-ordered and styled as in the PDF afterwards)
center = re.search(r"\\begin\{center\}(.*?)\\end\{center\}", body, flags=re.S).group(1)
topline = re.search(r"\\color\{muted\}(Progress report on Paper 2[^}]*)\}", center).group(1).replace("\\quad|\\quad", "  |  ")
body = re.sub(r"\\begin\{center\}.*?\\end\{center\}", "", body, count=1, flags=re.S)
(W / "report_conv.tex").write_text("\\documentclass{article}\n\\usepackage{amsmath,amssymb}\n" + macros +
                                   "\n\\begin{document}\n" + body + "\n\\end{document}\n")
(W / "meta.yaml").write_text('title: "Physics-informed neural networks with a GBT check|for the buckling of stiffened composite panels"\n'
                             f'subtitle: "{topline}"\nauthor: "Aya Medhat Elsayed"\n'
                             'date: "Institute for Lightweight Engineering and Structural Mechanics (LSM), TU Darmstadt"\n')
ref = build_reference(W)
raw = W / "raw.docx"
subprocess.run(["pandoc", "report_conv.tex", "--from=latex", "--metadata-file=meta.yaml", "--number-sections",
                "--reference-doc=" + str(ref), "--resource-path=.", "-o", str(raw)], cwd=W, check=True)
postprocess(raw, OUT)
print("written", OUT, "equations", count)
