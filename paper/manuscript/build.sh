#!/bin/sh
# Build the manuscript with the SiM WileyNJD template (xelatex, not pdflatex).
T=/home/imad-el-badisy/Desktop/BIOSTAT/PROJECTS/TEMPLATES/journals-templates/sim-wiley-njd
export TEXINPUTS=.:$T//: BSTINPUTS=.:$T:
cd "$(dirname "$0")"
[ -e Fonts ] || ln -s "$T/Fonts" Fonts
xelatex -interaction=nonstopmode fpkan-manuscript >/dev/null
bibtex fpkan-manuscript
xelatex -interaction=nonstopmode fpkan-manuscript >/dev/null
xelatex -interaction=nonstopmode fpkan-manuscript
