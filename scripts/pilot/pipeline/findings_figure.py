"""Published findings figure (FigureFindings): pre-specified published responses on measured and predicted profiles.
a, annotated tiles: rows are pairs of a finding and a test dataset, grouped by finding, columns are replicate B, replicate A,
   the reference covariance alone, matrix completion and CalPanel (framed). The value is the median score over the test
   perturbations of the pair (mean z-score of the genes of its set outside the panel). Blue tiles, finding detected
   (expected sign and P < 0.05 against random gene sets). Grey dataset labels, finding not detected in replicate B.
b, distance of the predicted score from replicate B, reference covariance alone against CalPanel, for the pairs detected
   in replicate B, logarithmic scales. Dashed line, equal distance.
Reads SUMMARY_DIR/findings.tsv. Writes FigureFindings.png (600 dpi) and FigureFindings.pdf.
Usage: python3 findings_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, sys
import plotly.graph_objects as go
from result_style import METHODS, DATASETS, BLACK, GREY, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
if not os.path.exists(os.path.join(SDIR, "findings.tsv")):
    sys.exit(0)
FN = {"isr_trna": "Integrated stress response, ATF4 targets", "p53_ribo": "Ribosomal protein knockdown, p53 targets",
      "hsp90_hsr": "HSP90 inhibition, heat shock genes", "gr_agonist": "Glucocorticoid agonists, receptor targets",
      "bet_hexim1": "BET inhibition, HEXIM1", "upr_er": "Endoplasmic reticulum knockdown, UPR targets",
      "ifng_jak": "Interferon gamma signalling", "cebp_myeloid": "C/EBP activation, myeloid genes",
      "tcr_activation": "T cell receptor knockdown, activation genes", "pluri_core": "Pluripotency factor knockdown"}
DOWN = {"ifng_jak", "tcr_activation", "pluri_core"}          # findings with an expected decrease
DL = {k: v[0] for k, v in DATASETS.items()}
DL.update({"K562_UPR": "K562 UPR", "neuron_CRISPRi": "Neurons CRISPRi", "neuron_CRISPRa": "Neurons CRISPRa",
           "drug_A549": "A549", "drug_MCF7": "MCF7", "drug_K562": "K562"})
COLS = [("repB", "Rep. B"), ("repA", "Rep. A"), ("ref", "Ref."), ("mc", "MC"), ("method", "<b>CalPanel</b>")]
ON, OFF = "#c5c9fd", "#ffffff"                               # detected: light Plotly blue

rows = rd(SDIR, "findings.tsv")
f_order = list(FN)
rows.sort(key=lambda r: (f_order.index(r["finding"]), list(DL).index(r["dataset"]) if r["dataset"] in DL else 99))
num = lambda r, k, c: float(r[f"{k}_{c}"]) if r[f"{k}_{c}"] not in ("", "nan", "NaN") else None


def det(r, k):
    v, p = num(r, k, "median_score"), num(r, k, "null_p")
    return v is not None and p is not None and p < 0.05 and (v < 0 if r["finding"] in DOWN else v > 0)


# a: one header row per finding, then its datasets
order = []
for f in f_order:
    rs = [r for r in rows if r["finding"] == f]
    if rs:
        order.append((None, FN[f])); order += [(r, None) for r in rs]
NR, NC = len(order), len(COLS)
fig = go.Figure()
lab = lambda r: DL.get(r["dataset"], r["dataset"])
fig.update_layout(xaxis=dict(domain=[0.27, 0.60], range=[-0.5, NC - 0.5], side="top", tickvals=list(range(NC)), ticktext=[c[1] for c in COLS], anchor="y"),
                  yaxis=dict(domain=[0.06, 0.94], range=[NR - 0.5, -0.5], tickvals=list(range(NR)), anchor="x",
                             ticktext=[f"<b>{h}</b>" if r is None else (lab(r) if r["present_in_replicate_B"] == "1" else f"<span style='color:{GREY}'>{lab(r)}</span>")
                                       for r, h in order]))
for i, (r, h) in enumerate(order):
    if r is None:
        continue
    for j, (k, _) in enumerate(COLS):
        v = num(r, k, "median_score")
        if v is None:
            continue
        on = det(r, k)
        fig.add_shape(type="rect", x0=j - 0.47, x1=j + 0.47, y0=i - 0.43, y1=i + 0.43, xref="x", yref="y", fillcolor=ON if on else OFF,
                      line=dict(color=ON if on else "#dddddd", width=0.8), layer="below")
        fig.add_annotation(text=f"{v:.1f}".replace("-0.0", "0.0"), x=j, y=i, xref="x", yref="y", showarrow=False, font=dict(family=FONT, size=9.5, color=BLACK if on else GREY))
fig.add_shape(type="rect", x0=NC - 1.5, x1=NC - 0.5, y0=-0.5, y1=NR - 0.5, xref="x", yref="y", line=dict(color=BLACK, width=1.6))
# key under a
fig.add_shape(type="rect", x0=0.27, x1=0.29, y0=0.012, y1=0.034, xref="paper", yref="paper", fillcolor=ON, line=dict(color=ON))
fig.add_annotation(text="Detected (expected sign, P < 0.05)", x=0.295, y=0.023, xref="paper", yref="paper", xanchor="left", yanchor="middle",
                   showarrow=False, font=dict(family=FONT, size=9.5, color=BLACK))

# b: distance from replicate B for the pairs detected in replicate B
pres = [r for r in rows if r["present_in_replicate_B"] == "1"]
d = [(abs(num(r, "ref", "median_score") - num(r, "repB", "median_score")), abs(num(r, "method", "median_score") - num(r, "repB", "median_score"))) for r in pres]
lo = min(min(a, b) for a, b in d) / 1.6
hi = max(max(a, b) for a, b in d) * 1.6
BX = [0.76, 1.0]
fig.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(color=BLACK, width=1, dash="dash"), showlegend=False,
                         xaxis="x2", yaxis="y2", hoverinfo="skip"))
fig.add_trace(go.Scatter(x=[a for a, _ in d], y=[b for _, b in d], mode="markers", showlegend=False, xaxis="x2", yaxis="y2",
                         marker=dict(symbol="circle", size=8, color=METHODS["method"][1], line=dict(color="white", width=0.8))))
nb = sum(b < a for a, b in d)
fig.add_annotation(text=f"CalPanel closer:<br>{nb} of {len(d)}", x=math.log10(hi / 1.1), y=math.log10(lo * 1.1), xref="x2", yref="y2",
                   xanchor="right", yanchor="bottom", showarrow=False, align="right", font=dict(family=FONT, size=9.5, color=BLACK))
TV = [t for t in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30) if lo <= t <= hi]
fig.update_layout(xaxis2=dict(domain=BX, type="log", anchor="y2", range=[math.log10(lo), math.log10(hi)], tickvals=TV, ticktext=[f"{t:g}" for t in TV],
                              title="Distance from replicate B,<br>reference covariance alone"),
                  yaxis2=dict(domain=[0.52, 0.94], type="log", anchor="x2", range=[math.log10(lo), math.log10(hi)], tickvals=TV, ticktext=[f"{t:g}" for t in TV],
                              title="Distance from replicate B,<br>CalPanel"))

layout(fig, w_mm=180, h_mm=150, l=8, r=10, t=16, b=10)
fig.update_xaxes(selector=dict(anchor="y"), showline=False, ticks="", side="top", tickangle=0, tickfont=dict(family=FONT, size=10, color=BLACK))
fig.update_yaxes(selector=dict(anchor="x"), showline=False, ticks="", tickfont=dict(family=FONT, size=10, color=BLACK))
fig.update_xaxes(selector=dict(anchor="y2"), title_standoff=6)
letter(fig, "a", 0.0, 0.995)
letter(fig, "b", BX[0] - 0.11, 0.995)
save(fig, OUT, "FigureFindings")
