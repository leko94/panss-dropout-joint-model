"""Builds the results report (PDF) from 06_report/tables/*.csv + *.tex captions and 06_report/figures/*.png.
Usage: python build_report.py <06_report folder> <out dir> [keyfindings.tex]"""
import sys, os, re, csv, glob, shutil, subprocess
src, out = sys.argv[1], sys.argv[2]; kf = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
SECTIONS = [("T1", "F1", "Data"), ("T2", "F2", "Do PANSS and CGI-Severity agree?"),
            ("T3", "F3", "Models"), ("T4", "F4", "Development trial (Peuskens): internal validation"),
            ("T5", "F5", "External validation (Marder active arms, Marder placebo, Remvig)"),
            ("T6", "F6", "Example patients and app check"), ("T7", "F7", "Why prediction is limited (post hoc, Addendum 5)")]
BR = "\\\\"
def esc(s):
    s = str(s)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("$", r"\$"), ("{", r"\{"), ("}", r"\}"), ("~", r"\textasciitilde{}"), ("^", r"\^{}")]:
        s = s.replace(a, b)
    return s.replace("<=", r"$\le$").replace(">=", r"$\ge$")
def cap(stem):
    t = os.path.join(src, "tables", stem + ".tex")
    if os.path.exists(t):
        m = re.search(r"\\caption\{(.*)\}", open(t, encoding="utf-8").read())
        if m: return m.group(1)
    return esc(stem.split("_", 1)[1].replace("_", " "))
def fmt(v):
    try:
        x = float(v)
        if v.strip().lstrip("-").isdigit(): return v
        return f"{x:.3f}" if abs(x) < 1000 else f"{x:.1f}"
    except Exception: return esc(v)
def table(stem):
    rows = list(csv.reader(open(os.path.join(src, "tables", stem + ".csv"), encoding="utf-8")))
    if not rows: return ""
    h, body = rows[0], rows[1:]; n = len(h)
    size = r"\scriptsize" if n <= 12 else r"\tiny"
    def isnum(v):
        try: float(v); return True
        except Exception: return v.strip() in ("", "NA")
    spec = "".join("r" if all(isnum((r + [""] * n)[j]) for r in body) else "l" for j in range(n))
    o = [r"\begingroup" + size + r"\setlength{\tabcolsep}{3pt}", r"\begin{longtable}{" + spec + "}",
         r"\caption{" + cap(stem) + r" \textnormal{(" + esc(stem.split("_")[0]) + ")}}" + BR, r"\hline",
         " & ".join(r"\textbf{" + esc(x) + "}" for x in h) + BR + r" \hline\endfirsthead",
         " & ".join(r"\textbf{" + esc(x) + "}" for x in h) + BR + r" \hline\endhead", r"\hline\endfoot"]
    o += [" & ".join(fmt(x) for x in (r + [""] * n)[:n]) + BR for r in body]
    o += [r"\end{longtable}\endgroup", ""]
    return "\n".join(o)
tabs = sorted({os.path.basename(f)[:-4] for f in glob.glob(os.path.join(src, "tables", "T*.csv"))})
figs = sorted(glob.glob(os.path.join(src, "figures", "F*.png")))
os.makedirs(os.path.join(out, "figures"), exist_ok=True)
L = [r"""\documentclass[10pt]{article}
\usepackage[a4paper,landscape,margin=1.6cm]{geometry}
\usepackage{longtable,graphicx,booktabs,hyperref,caption}
\captionsetup{font=small,labelfont=bf}
\title{PANSS and CGI-Severity: agreement and dynamic prediction of dropout\\\large Results report (all tables and figures)}
\author{N.\ Ngcobo}\date{\today}
\begin{document}\maketitle
\noindent Generated automatically from the analysis outputs (06\_report). Every number here comes from the CSV tables written by the R scripts; nothing is typed by hand.
Development trial: Peuskens (all patients, 5-fold cross-validation). Validation trials: Marder (active arms; placebo reported separately) and Remvig, opened once after all models were fixed.
\tableofcontents\clearpage"""]
if kf and os.path.exists(kf): L += [r"\section{Key findings}", open(kf, encoding="utf-8").read(), r"\clearpage"]
for tp, fp, title in SECTIONS:
    ts = [t for t in tabs if t.startswith(tp)]; fs = [f for f in figs if os.path.basename(f).startswith(fp)]
    if not ts and not fs: continue
    L.append(r"\section{" + title + "}")
    for f in fs:
        b = os.path.basename(f); shutil.copy(f, os.path.join(out, "figures", b))
        L += [r"\begin{figure}[h!]\centering\includegraphics[width=0.8\linewidth,height=0.75\textheight,keepaspectratio]{figures/" + b + "}",
              r"\caption{" + esc(b[:-4].split("_", 1)[1].replace("_", " ")) + " (" + esc(b.split("_")[0]) + r")}\end{figure}", r"\clearpage"]
    for t in ts: L.append(table(t))
    L.append(r"\clearpage")
L.append(r"\end{document}")
open(os.path.join(out, "report.tex"), "w", encoding="utf-8").write("\n".join(L))
for _ in range(3):
    r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "report.tex"], cwd=out, capture_output=True, text=True)
print("pdflatex exit", r.returncode); print("\n".join(l for l in r.stdout.splitlines() if l.startswith("!"))[:2000])
