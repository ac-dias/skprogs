#!/usr/bin/env python3
"""Converts installation.rst and usage.rst into the chapters of skprogs-manual.tex (pandoc + small fixes).

Run in this folder, then: latexmk -pdf skprogs-manual.tex
"""
import re
import subprocess

WRAP = r">{\raggedright\arraybackslash}p"
CHAPTERS = [("installation", "Installation", "ch:installation"), ("usage", "Usage", "ch:usage")]

for name, title, label in CHAPTERS:
    tex = subprocess.run(["pandoc", "-f", "rst", "-t", "latex", "--top-level-division=chapter", f"{name}.rst"],
                         check=True, capture_output=True, text=True).stdout
    head = (r"\hypertarget{skprogs-" + name + r"}{%" + "\n" + r"\chapter{SkProgs " + name + r"}\label{skprogs-"
            + name + "}}")
    assert head in tex, f"unexpected chapter heading in {name}"
    tex = tex.replace(head, r"\chapter{" + title + r"}\label{" + label + "}")
    # section labels are per file (both guides have a 'testing'): prefix them with the chapter name
    tex = re.sub(r"\\(hypertarget|label)\{(?!ch:)", lambda m: "\\" + m.group(1) + "{" + name + "-", tex)
    for other, _, olabel in CHAPTERS:  # links between the guides become chapter references
        tex = tex.replace(r"\url{" + other + ".rst}", r"chapter~\ref{" + olabel + "}")
        tex = re.sub(r"\\href\{" + other + r"\.rst\}\{[^}]*\}", r"chapter~\\ref{" + olabel + "}", tex)
    # last column of two/three-column tables wraps instead of running past the margin
    tex = tex.replace(r"\begin{longtable}[]{@{}ll@{}}", r"\begin{longtable}[]{@{}l" + WRAP + r"{0.6\linewidth}@{}}")
    tex = tex.replace(r"\begin{longtable}[]{@{}lll@{}}", r"\begin{longtable}[]{@{}ll" + WRAP + r"{0.48\linewidth}@{}}")
    verbatim = False
    for line in tex.splitlines():
        verbatim = (verbatim or line.startswith(r"\begin{verbatim}")) and not line.startswith(r"\end{verbatim}")
        if verbatim and len(line) > 88:
            print(f"warning: {name}: long command line (shorten it in the .rst): {line}")
    with open(f"{name}.tex", "w") as fh:
        fh.write(f"% generated from {name}.rst by rst2tex.py; edit the .rst and rerun\n" + tex)
    print(f"{name}.tex written")
