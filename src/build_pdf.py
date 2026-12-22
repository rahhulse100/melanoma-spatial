import re, subprocess, pathlib, sys, shutil

SRC = pathlib.Path("manuscript.md").read_text()
OUT = pathlib.Path("tex"); OUT.mkdir(exist_ok=True)

# ---------- 1. fix the broken heading hierarchy ----------
for h in ["Why a permutation null is too narrow",
          "A null that preserves autocorrelation",
          "A diagnostic that can be computed before any test is run"]:
    SRC = SRC.replace(f"### {h}", f"#### {h}")

# ---------- 2. split the document ----------
title = re.search(r"(?m)^# (.+)$", SRC).group(1)
SRC = re.sub(r"(?m)^# .+$", "", SRC, count=1)
SRC = re.sub(r"(?m)^Dec \d+, 2026 · @God\s*$", "", SRC)

def cut(name, text):
    m = re.search(rf"(?ms)^## {name}\s*\n(.*?)(?=^## |\Z)", text)
    return (m.group(1).strip(), text[:m.start()] + text[m.end():]) if m else ("", text)

abstract, SRC = cut("Abstract", SRC)
legends,  SRC = cut("Figure legends", SRC)
refs,     SRC = cut("References", SRC)

keywords = ""
m = re.search(r"(?m)^\*\*Keywords:\*\*(.+)$", abstract)
if m:
    keywords = m.group(1).strip(); abstract = abstract[:m.start()].strip()

# ---------- 3. equations: fenced latex -> numbered display ----------
eqs = []
def eq_sub(m):
    eqs.append(m.group(1).strip())
    return f"\n\nQQEQUATION{len(eqs)}QQ\n\n"
body = re.sub(r"```latex\n(.*?)\n```", eq_sub, SRC, flags=re.S)

tables = []
def tbl_sub(m):
    rows = [r.strip() for r in m.group(0).strip().split("\n") if r.strip().startswith("|")]
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    cells = [c for c in cells if not all(set(x) <= set("-: ") for x in c)]
    head, rest = cells[0], cells[1:]
    ncol = len(head)
    spec = "@{}l" + "l"*(ncol-2) + "p{0.52\\linewidth}@{}" if ncol >= 3 else "@{}" + "l"*ncol + "@{}"
    esc = lambda x: x.replace("&","\\&").replace("%","\\%").replace("_","\\_")
    out = ["\\begin{table}[t]\\centering\\small",
           "\\begin{tabular}{" + spec + "}", "\\toprule",
           " & ".join("\\textbf{" + esc(h) + "}" for h in head) + " \\\\", "\\midrule"]
    for r in rest:
        out.append(" & ".join(esc(x) for x in r) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    tables.append("\n".join(out))
    return f"\n\nQQTABLE{len(tables)}QQ\n\n"
body = re.sub(r"(?m)^\|.*(?:\n^\|.*)+", tbl_sub, body)

# ---------- 4. markdown -> latex fragment ----------
SUP = {"\u2070":"0","\u00b9":"1","\u00b2":"2","\u00b3":"3","\u2074":"4","\u2075":"5",
       "\u2076":"6","\u2077":"7","\u2078":"8","\u2079":"9","\u207b":"-"}
MATHMAP = [
    ("rho\\_x(d)", "$\\rho_x(d)$"), ("rho\\_y(d)", "$\\rho_y(d)$"),
    ("rho_x(d)",   "$\\rho_x(d)$"), ("rho_y(d)",   "$\\rho_y(d)$"),
    ("n\\_eff",    "$n_{\\mathrm{eff}}$"), ("n_eff", "$n_{\\mathrm{eff}}$"),
]
def _math(md):
    for a, b in MATHMAP:
        md = md.replace(a, b)
    return md

def _sup(md):
    return re.sub("[" + "".join(SUP) + "]+",
                  lambda m: "$^{" + "".join(SUP[c] for c in m.group(0)) + "}$", md)

def md2tex(md):
    md = _math(_sup(md))
    if not md.strip(): return ""
    r = subprocess.run(["pandoc","-f","markdown","-t","latex","--wrap=preserve"],
                       input=md, capture_output=True, text=True)
    if r.returncode: sys.exit("pandoc failed: " + r.stderr[:800])
    return r.stdout

body_tex   = md2tex(body)
abs_tex    = md2tex(abstract)
refs_tex   = md2tex(refs)
legends_md = legends

# restore equations as numbered display math
for i, e in enumerate(eqs, 1):
    body_tex = body_tex.replace(f"QQEQUATION{i}QQ",
        "\\begin{equation}\n" + e + "\n\\label{eq:%d}\n\\end{equation}" % i)

# ---------- 5. longtable -> spanning table* ----------
for i, tb_ in enumerate(tables, 1):
    body_tex = body_tex.replace(f"QQTABLE{i}QQ", tb_)

# references as a tight numbered list
refs_tex = refs_tex.replace("\\begin{enumerate}", "\\begin{enumerate}[leftmargin=1.4em,itemsep=1pt,parsep=0pt,topsep=2pt,label=\\arabic*.]")
refs_tex = re.sub(r"\\tightlist\n", "", refs_tex)
body_tex = re.sub(r"\\tightlist\n", "", body_tex)

PREAMBLE = r"""
\documentclass[9pt,a4paper,twocolumn]{extarticle}
\usepackage{fontspec}
\usepackage[a4paper,left=49pt,right=50pt,top=35pt,bottom=34pt,columnsep=14pt]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{caption}
\usepackage{booktabs}
\usepackage{enumitem}
\usepackage[dvipsnames]{xcolor}
\usepackage{titlesec}
\usepackage[hidelinks]{hyperref}
\usepackage{microtype}
\usepackage{ragged2e}
\usepackage{newunicodechar}
\newunicodechar{ρ}{\ensuremath{\rho}}
\newunicodechar{α}{\ensuremath{\alpha}}
\newunicodechar{τ}{\ensuremath{\tau}}
\newunicodechar{σ}{\ensuremath{\sigma}}
\newunicodechar{μ}{\ensuremath{\mu}}
\newunicodechar{β}{\ensuremath{\beta}}
\newunicodechar{γ}{\ensuremath{\gamma}}
\newunicodechar{δ}{\ensuremath{\delta}}
\newunicodechar{χ}{\ensuremath{\chi}}
\newunicodechar{×}{\ensuremath{\times}}
\newunicodechar{−}{\ensuremath{-}}

\definecolor{FrontBlue}{HTML}{1A7BB9}
\hypersetup{colorlinks=true,linkcolor=FrontBlue,urlcolor=FrontBlue,citecolor=FrontBlue}

% Body: Crimson Text. Headings: Open Sans. Both matched to the reference by advance width.
\setmainfont{CrimsonText}[
  Path=./fonts/, Extension=.ttf,
  UprightFont=*-Regular, ItalicFont=*-Italic,
  BoldFont=*-SemiBold, BoldItalicFont=*-SemiBoldItalic]
\setsansfont{OpenSans}[
  Path=./fonts/, Extension=.ttf,
  UprightFont=*-Regular, ItalicFont=*-Italic,
  BoldFont=*-Semibold, BoldItalicFont=*-SemiboldItalic]
\newfontfamily\headfont{OpenSans}[
  Path=./fonts/, Extension=.ttf,
  UprightFont=*-Light, ItalicFont=*-Italic,
  BoldFont=*-Regular, BoldItalicFont=*-Italic]
\setmonofont{Liberation Mono}[Scale=0.82]

% reference: body 9pt on 12.5pt leading
\renewcommand{\normalsize}{\fontsize{9}{12.5}\selectfont}
\normalsize

\titleformat{\section}{\headfont\fontsize{12}{14.5}\selectfont\color{black}}{}{0pt}{}
\titlespacing*{\section}{0pt}{11pt}{4pt}
\titleformat{\subsection}{\headfont\fontsize{10}{12.5}\selectfont\color{black}}{}{0pt}{}
\titlespacing*{\subsection}{0pt}{9pt}{3pt}
\titleformat{\subsubsection}{\sffamily\fontsize{8.5}{11}\selectfont\bfseries\color{black}}{}{0pt}{}
\titlespacing*{\subsubsection}{0pt}{7pt}{2pt}
\titleformat{\paragraph}[runin]{\sffamily\fontsize{8.5}{11}\selectfont\bfseries}{}{0pt}{}[.]
\titlespacing*{\paragraph}{0pt}{6pt}{0.6em}

\setlength{\parindent}{1.1em}
\setlength{\parskip}{0pt}
\frenchspacing
\widowpenalty=10000 \clubpenalty=10000
\sloppy
\begin{document}
"""

TITLEBLOCK = r"""
\twocolumn[
\begin{@twocolumnfalse}
\vspace*{-0.2cm}
{\headfont\fontsize{21}{25}\selectfont TITLEHERE\par}
\vspace{14pt}
{\sffamily\fontsize{11}{13.5}\selectfont AUTHORLINE\par}
\vspace{7pt}
{\sffamily\fontsize{7}{9}\selectfont AFFILHERE\par}
\vspace{14pt}
\noindent\rule{\textwidth}{0.4pt}
\vspace{7pt}
{\fontsize{9}{12.5}\selectfont\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}\par
ABSTRACTHERE\par}
\vspace{5pt}
{\fontsize{9}{12.5}\selectfont\noindent\textbf{Keywords:} KEYWORDSHERE\par}
\vspace{5pt}
\noindent\rule{\textwidth}{0.4pt}
\vspace{11pt}
\end{@twocolumnfalse}
]
"""

AUTHORS = r"Rahhul S. Elangovan\textsuperscript{1}, Kaili Liu\textsuperscript{1}, Hua Zhong\textsuperscript{1} and Wei R. Chen\textsuperscript{1*}"
AFFIL   = (r"\textsuperscript{1}Stephenson School of Biomedical Engineering, University of Oklahoma, Norman, OK, USA\\[2pt]"
           r"\textsuperscript{*}Correspondence: Wei R. Chen, Wei-R-Chen@ou.edu; 173 Felgar Street, Room 309, Gallogly Hall, Norman, OK 73019, USA")

title_tex = md2tex(title).strip().replace("\n"," ")
tb = (TITLEBLOCK.replace("TITLEHERE", title_tex)
                .replace("AUTHORLINE", AUTHORS)
                .replace("AFFILHERE", AFFIL)
                .replace("ABSTRACTHERE", abs_tex.strip())
                .replace("KEYWORDSHERE", keywords))

doc = (PREAMBLE + tb + body_tex
       + "\n\n\\section*{Figure legends}\n" + md2tex(legends_md)
       + "\n\n\\section*{References}\n{\\fontsize{8.5}{10.2}\\selectfont\n" + refs_tex + "}\n"
       + "\n\\end{document}\n")
(OUT/"manuscript.tex").write_text(doc)
print("manuscript.tex written:", len(doc), "chars;", len(eqs), "equations")

# ---------- 6. figures document ----------
leg = {}
for m in re.finditer(r"(?ms)^(\*\*Figure (\d)\..*?)(?=^\*\*Figure \d\.|\Z)", legends_md):
    leg[m.group(2)] = m.group(1).strip()

figdoc = [PREAMBLE.replace("twocolumn]","]"), r"\pagestyle{empty}"]
figdoc.append(r"{\headfont\fontsize{16}{19}\selectfont Figures\par}\vspace{4pt}")
figdoc.append(r"{\fontsize{9}{11}\selectfont\itshape " + title_tex + r"\par}\vspace{10pt}" + "\n")
for n in sorted(leg):
    img = f"Figure{n}.png"
    if not pathlib.Path(img).exists(): continue
    shutil.copy(img, OUT/img)
    figdoc.append(r"\begin{center}\includegraphics[width=\linewidth]{" + img + r"}\end{center}")
    figdoc.append(r"\vspace{2pt}{\fontsize{8.5}{10.5}\selectfont " + md2tex(leg[n]).strip() + r"\par}")
    figdoc.append(r"\clearpage")
figdoc.append(r"\end{document}")
(OUT/"figures.tex").write_text("\n".join(figdoc))
print("figures.tex written for figures:", sorted(leg))

# ---------- 7. combined document: figures placed where they are first cited ----------
# Each figure becomes a full-width float anchored at the paragraph that first
# mentions it, with its legend beneath. The legend section is dropped, since
# every legend now sits with its figure.
combined = body_tex
placed = []
for n in sorted(leg, key=int):
    img = f"Figure{n}.png"
    if not pathlib.Path(img).exists():
        continue
    # first textual reference to this figure in the body
    pat = re.compile(r"(\\textbf\{Figure " + n + r"[A-Z]?\}|Figure~?" + n + r"\b)")
    m = pat.search(combined)
    if not m:
        continue
    # insert after the end of the paragraph containing that reference
    end = combined.find("\n\n", m.end())
    if end == -1:
        end = len(combined)
    block = ("\n\n\\begin{figure*}[tb]\n\\centering\n"
             r"\includegraphics[width=\textwidth]{" + img + "}\n"
             r"\caption*{\fontsize{8.5}{10.5}\selectfont " + md2tex(leg[n]).strip() + "}\n"
             "\\end{figure*}\n")
    combined = combined[:end] + block + combined[end:]
    placed.append(n)

combdoc = (PREAMBLE + "\n" + tb + combined
           + "\n\n\\section*{References}\n{\\fontsize{8.5}{10.2}\\selectfont\n" + refs_tex + "}\n"
           + "\n\\end{document}\n")
(OUT/"combined.tex").write_text(combdoc)
print("combined.tex written; figures placed at first citation:", placed)
