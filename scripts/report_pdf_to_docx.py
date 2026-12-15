"""Word version of the progress report that looks exactly like the PDF.

Every PDF page is rendered at 220 dpi, reduced to 256 colours (white kept pure white) and placed as a full A4
page in Word (zero margins, one section per page). The text is therefore not editable in Word; for an editable
(but differently laid out) version see scripts/report_to_docx.py.
Usage: python3 scripts/report_pdf_to_docx.py
"""
import glob, shutil, subprocess
from pathlib import Path
import docx
from docx.enum.section import WD_SECTION
from docx.shared import Mm, Pt
from PIL import Image

PDF = Path("reports/gamm2027_report/Paper2_progress_report_Elsayed.pdf")
OUT = Path("reports/gamm2027_report/Paper2_progress_report_Elsayed.docx")
W = Path("/tmp/report_pages"); shutil.rmtree(W, ignore_errors=True); W.mkdir(parents=True)
subprocess.run(["pdftoppm", "-png", "-r", "220", str(PDF), str(W / "pg")], check=True)

d = docx.Document()
d.core_properties.author = "Aya Medhat Elsayed"
d.core_properties.title = "Physics-informed neural networks with a GBT check for the buckling of stiffened composite panels"
for i, f in enumerate(sorted(glob.glob(str(W / "pg-*.png")))):
    q = Image.open(f).convert("RGB").quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
    pal = q.getpalette()
    for k in range(0, len(pal), 3):
        if min(pal[k:k + 3]) >= 250:
            pal[k:k + 3] = [255, 255, 255]
    q.putpalette(pal); q.save(f)
    sec = d.sections[0] if i == 0 else d.add_section(WD_SECTION.NEW_PAGE)
    sec.page_width, sec.page_height = Mm(210), Mm(297)
    for a in ("top_margin", "bottom_margin", "left_margin", "right_margin", "header_distance", "footer_distance"):
        setattr(sec, a, Mm(0))
    p = d.add_paragraph()
    pf = p.paragraph_format; pf.space_before = pf.space_after = Pt(0); pf.line_spacing = 1.0
    p.add_run().add_picture(f, width=Mm(210), height=Mm(296.5))
d.save(OUT)
print("written", OUT)
