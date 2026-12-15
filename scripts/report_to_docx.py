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

# ---- equation numbers
count = 0
def number_env(m):
    global count
    env, content = m.group(1), m.group(2)
    if env == "equation":
        count += 1; n = str(count)
        labs = re.findall(r"\\label\{([^}]*)\}", content)
        for l in labs:
            assert lab[l] == n, (l, lab[l], n)
        content = re.sub(r"\\label\{[^}]*\}", "", content).rstrip().rstrip(",.")  # keep text punctuation out of tag
        tail = m.group(2).rstrip()
        punct = "," if re.search(r",\s*(\\label\{[^}]*\})?\s*$", m.group(2)) else ("." if re.search(r"\.\s*(\\label\{[^}]*\})?\s*$", m.group(2)) else "")
        return "\\begin{equation}" + content + punct + "\\qquad\\qquad(" + n + ")\\end{equation}"
    rows = re.split(r"\\\\", content)
    out = []
    for r in rows:
        if "\\nonumber" in r:
            out.append(r.replace("\\nonumber", "")); continue
        count += 1; n = str(count)
        for l in re.findall(r"\\label\{([^}]*)\}", r):
            assert lab[l] == n, (l, lab[l], n)
        r = re.sub(r"\\label\{[^}]*\}", "", r).rstrip()
        out.append(r + "\\qquad\\qquad(" + n + ")")
    return "\\begin{align}" + "\\\\".join(out) + "\\end{align}"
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

# ---- title block -> pandoc metadata
body = re.sub(r"\\begin\{center\}.*?\\end\{center\}", "", body, count=1, flags=re.S)
title = "Physics-informed neural networks with a GBT check for the buckling of stiffened composite panels"

(W / "report_conv.tex").write_text("\\documentclass{article}\n\\usepackage{amsmath,amssymb}\n" + macros +
                                   "\n\\begin{document}\n" + body + "\n\\end{document}\n")
meta = W / "meta.yaml"
meta.write_text(f'title: "{title}"\nsubtitle: "Progress report on Paper 2"\n'
                'author: "Aya Medhat Elsayed — Institute for Lightweight Engineering and Structural Mechanics (LSM), TU Darmstadt"\n'
                'date: "26 November 2026, revised 9 December 2026"\n')
subprocess.run(["pandoc", "report_conv.tex", "--from=latex", "--metadata-file=meta.yaml", "--number-sections",
                "--resource-path=.", "-o", str(OUT.resolve())], cwd=W, check=True)
print("written", OUT, "equations", count)
