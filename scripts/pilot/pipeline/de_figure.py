"""Differential expression figure (FigureDE), 100 calibration perturbations per test dataset, mean over splits.
Annotated tiles, test datasets as rows and methods as columns.
a, recall (%) of the DE genes of replicate B. Colour on a logarithmic scale, darker is higher.
b, sign discordance (%) among calls with |z| > 3 in replicate B, with the split-half replicate as the last column.
   Colour on a logarithmic scale, darker is higher.
Reads SUMMARY_DIR/de.tsv. Writes FigureDE.png (600 dpi) and FigureDE.pdf.
Usage: python3 de_figure.py SUMMARY_DIR OUT_DIR"""
import math, sys
from plotly.subplots import make_subplots
from result_style import rd, layout, letter, save
from tiles import panel, row_labels, rows_of, clean, GOOD, BAD

SDIR, OUT = sys.argv[1], sys.argv[2]
KEYS = ["knn", "sparse", "atlas_only", "softimpute", "method"]


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


tab = {}
for r in rd(SDIR, "de.tsv"):
    tab.setdefault(r["measure"], {})[r["screen"]] = {k: num(r.get(k)) for k in KEYS + ["replicate_floor"]}
order = rows_of(list(tab["de_recall"]))
pct = lambda m: (lambda d, c: None if tab[m].get(d, {}).get(c) is None else 100 * tab[m][d][c])

fig = make_subplots(1, 2, column_widths=[5, 6], horizontal_spacing=0.07, shared_yaxes=True)
panel(fig, 1, order, KEYS, pct("de_recall"), GOOD, kind="pct", log=True,
      title="Recall of DE genes of replicate B (%)")
# discordance: zero values are coloured as the lowest non-zero value
panel(fig, 2, order, KEYS + ["replicate_floor"], pct("de_conf_opp"), BAD, kind="pct", log=True,
      title="Sign discordance among calls with |z| > 3 (%)")
row_labels(fig, order)
H_MM = 22 + 5.6 * len(order)
layout(fig, 180, H_MM, l=118, r=6, t=40, b=34)
clean(fig)
letter(fig, "a", -118 / (fig.layout.width - 124), 1.0)
letter(fig, "b", fig.layout.xaxis2.domain[0] - 0.02, 1.0)
fig.update_annotations(selector=dict(text="<b>a</b>"), yshift=16)
fig.update_annotations(selector=dict(text="<b>b</b>"), yshift=16)
save(fig, OUT, "FigureDE")
