"""Downstream analyses figure (FigureDownstream), 100 calibration perturbations per test dataset, mean over splits.
Annotated tiles, test datasets as rows and profiles as columns, darker is higher within a panel.
a, b, precision of gene set calls (Hallmark, GO biological process) at the number of calls of replicate B.
c, median Spearman correlation with replicate B of the response of the 500 most variable genes across test perturbations.
d, AUROC of same-complex pairs (CORUM) from pairwise profile correlation, with replicate B and permuted complex labels,
   in the test datasets with at least 5 such pairs in every split (empty tiles otherwise).
Reads SUMMARY_DIR/downstream.tsv. Writes FigureDownstream.png (600 dpi) and FigureDownstream.pdf.
Usage: python3 downstream_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, sys
from plotly.subplots import make_subplots
from result_style import rd, layout, letter, save
from tiles import panel, rows_of, clean, GOOD

SDIR, OUT = sys.argv[1], sys.argv[2]
if not os.path.exists(os.path.join(SDIR, "downstream.tsv")):
    sys.exit(0)
COLS = ["ref", "mc", "method", "repA"]


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


tab = {(r["screen"], r["analysis"], r["measure"]): r for r in rd(SDIR, "downstream.tsv")}
present = lambda an, me: [s for (s, a, m) in tab if a == an and m == me and num(tab[(s, a, m)]["method"]) is not None]
val = lambda an, me: (lambda d, c: num(tab[(d, an, me)][c]) if (d, an, me) in tab else None)

all_rows = rows_of(present("enrichment_hallmark", "precision_matched"))
fig = make_subplots(2, 2, column_widths=[1, 1.3], horizontal_spacing=0.035, vertical_spacing=0.10,
                    row_heights=[len(all_rows), len(all_rows)])
P = [(1, 1, all_rows, COLS, ("enrichment_hallmark", "precision_matched"), "Precision of Hallmark gene sets"),
     (1, 2, all_rows, COLS, ("enrichment_gobp", "precision_matched"), "Precision of GO biological process terms"),
     (2, 1, all_rows, COLS, ("regulators", "spearman_top500"), "Spearman correlation, 500 most variable genes"),
     (2, 2, all_rows, COLS + ["replicate_B", "permuted"], ("complexes", "auroc"), "AUROC of same-complex pairs")]
for r, c, rows, cols, (an, me), title in P:
    panel(fig, c, rows, cols, val(an, me), GOOD, kind="num", title=title, row=r, ncols=2, labels={} if c == 1 else None)
H_MM = 40 + 2 * 5.2 * len(all_rows)
layout(fig, 180, H_MM, l=112, r=6, t=34, b=30)
clean(fig)
fig.update_yaxes(showticklabels=False, col=2)
W = fig.layout.width - 118
for lab, ax in (("a", "xaxis"), ("b", "xaxis2"), ("c", "xaxis3"), ("d", "xaxis4")):
    x0 = getattr(fig.layout, ax).domain[0]
    yax = getattr(fig.layout, "y" + ax[1:])
    letter(fig, lab, (-112 / W) if lab in "ac" else x0 - 0.03, yax.domain[1])
    fig.update_annotations(selector=dict(text=f"<b>{lab}</b>"), yshift=18)
save(fig, OUT, "FigureDownstream")
