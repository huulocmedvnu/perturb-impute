"""Published findings figure (FigureFindings): pre-specified published responses on measured and predicted profiles.
a, median score over the test perturbations of a finding (mean z-score of the genes of its set outside the panel) in each
   test dataset, for replicate B, replicate A, the reference covariance alone, matrix completion and CalPanel.
   Rows grouped by finding. Grey dataset labels: finding not detected in replicate B. Values beyond the axis are written
   at the right edge.
b, distance of the predicted score from replicate B, reference covariance alone against CalPanel, for the
   pairs detected in replicate B. Dashed line, equal distance.
Reads SUMMARY_DIR/findings.tsv. Writes FigureFindings.png (600 dpi) and FigureFindings.pdf.
Usage: python3 findings_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, sys
import plotly.graph_objects as go
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, REF, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
if not os.path.exists(os.path.join(SDIR, "findings.tsv")):
    sys.exit(0)
FN = {"isr_trna": "Integrated stress response, ATF4 targets", "p53_ribo": "Ribosomal protein knockdown, p53 targets",
      "hsp90_hsr": "HSP90 inhibition, heat shock genes", "gr_agonist": "Glucocorticoid agonists, receptor targets",
      "bet_hexim1": "BET inhibition, HEXIM1", "upr_er": "Endoplasmic reticulum knockdown, UPR targets",
      "ifng_jak": "Interferon gamma signalling", "cebp_myeloid": "C/EBP activation, myeloid genes",
      "tcr_activation": "T cell receptor knockdown, activation genes", "pluri_core": "Pluripotency factor knockdown"}
DL = {k: v[0] for k, v in DATASETS.items()}
DL.update({"K562_UPR": "K562 UPR", "neuron_CRISPRi": "Neurons CRISPRi", "neuron_CRISPRa": "Neurons CRISPRa",
           "drug_A549": "A549", "drug_MCF7": "MCF7", "drug_K562": "K562"})
# drawing order, CalPanel last; (column prefix, label, colour, symbol, size)
KINDS = [("repB", "Replicate B", BLACK, "line-ns-open", 13), ("repA", "Replicate A", BLACK, "x", 8),
         ("ref", METHODS["atlas_only"][0], METHODS["atlas_only"][1], "diamond-open", 8),
         ("mc", METHODS["softimpute"][0], METHODS["softimpute"][1], "x-thin-open", 8),
         ("method", METHODS["method"][0], METHODS["method"][1], "circle", 9)]
XMAX, XMIN = 7.0, -1.0

rows = rd(SDIR, "findings.tsv")
f_order = list(dict.fromkeys(FN))
rows.sort(key=lambda r: (f_order.index(r["finding"]), list(DL).index(r["dataset"]) if r["dataset"] in DL else 99))
val = lambda r, k: float(r[k + "_median_score"]) if r[k + "_median_score"] not in ("", "nan") else None

fig = go.Figure()
AX = [0.30, 0.66]
BX = [0.80, 1.0]
fig.update_layout(xaxis=dict(domain=AX, range=[XMIN, XMAX + 0.3], tickvals=list(range(-1, 8)), anchor="y",
                             title="Median gene set score (mean z-score)"),
                  yaxis=dict(domain=[0, 0.97]),
                  xaxis2=dict(domain=BX, type="log", anchor="y2", title="Distance from replicate B,<br>reference covariance alone"),
                  yaxis2=dict(domain=[0.47, 0.97], type="log", anchor="x2", title="Distance from replicate B,<br>CalPanel"))

# a: row positions, a header row per finding
y, ypos, ticks, heads = 0, {}, [], []
for f in f_order:
    rs = [r for r in rows if r["finding"] == f]
    if not rs:
        continue
    heads.append((FN[f], y)); y += 1
    for r in rs:
        ypos[(f, r["dataset"])] = y
        ticks.append((y, DL.get(r["dataset"], r["dataset"]), r["present_in_replicate_B"] == "1"))
        y += 1
NY = y
fig.add_shape(type="line", x0=0, x1=0, y0=0, y1=1, xref="x", yref="y domain", line=dict(color=GREY, width=1, dash="dot"))
for r in rows:
    vs = [v for v in (val(r, k) for k, *_ in KINDS) if v is not None]
    yy = ypos[(r["finding"], r["dataset"])]
    fig.add_trace(go.Scatter(x=[max(min(vs), XMIN), min(max(vs), XMAX)], y=[yy, yy], mode="lines", line=dict(color=LIGHT, width=4),
                             hoverinfo="skip", showlegend=False, xaxis="x", yaxis="y"))
for k, lab, col, sym, size in KINDS:
    xs, ys = [], []
    for r in rows:
        v = val(r, k)
        if v is None:
            continue
        xs.append(min(v, XMAX)); ys.append(ypos[(r["finding"], r["dataset"])])
    line_w = 2 if k == "repB" else (1.6 if sym.endswith("open") else 0.8)
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", name=lab, xaxis="x", yaxis="y", cliponaxis=False,
                             marker=dict(symbol=sym, size=size, color=col, line=dict(color=col, width=line_w))))
# values beyond the axis
for r in rows:
    over = [(lab.split(",")[0] if k != "method" else "CalPanel", val(r, k)) for k, lab, *_ in KINDS if val(r, k) is not None and val(r, k) > XMAX]
    if over:
        short = {"Replicate B": "B", "Replicate A": "A", "CalPanel": "CalPanel", "Reference covariance": "reference", "Matrix completion": "completion"}
        txt = ", ".join(f"{short.get(n, n)} {v:.1f}" for n, v in over)
        fig.add_annotation(text=txt, x=XMAX + 0.3, xref="x", y=ypos[(r["finding"], r["dataset"])] + 0.55, yref="y", xanchor="right",
                           yanchor="middle", showarrow=False, font=dict(family=FONT, size=9, color=REF))
fig.update_layout(yaxis=dict(range=[NY - 0.4, -0.6], tickvals=[t[0] for t in ticks],
                             ticktext=[t[1] if t[2] else f"<span style='color:{GREY}'>{t[1]}</span>" for t in ticks]))
for name, p in heads:
    fig.add_annotation(text=f"<b>{name}</b>", x=0.0, xref="paper", y=p, yref="y", xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(family=FONT, size=10.5, color=BLACK))

# b: distance from replicate B for the pairs detected in replicate B
pres = [r for r in rows if r["present_in_replicate_B"] == "1"]
d = [(abs(val(r, "ref") - val(r, "repB")), abs(val(r, "method") - val(r, "repB"))) for r in pres]
lo = min(min(a, b) for a, b in d) / 1.6
hi = max(max(a, b) for a, b in d) * 1.6
fig.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(color=BLACK, width=1, dash="dash"), showlegend=False,
                         xaxis="x2", yaxis="y2", hoverinfo="skip"))
col = METHODS["method"][1]
fig.add_trace(go.Scatter(x=[a for a, _ in d], y=[b for _, b in d], mode="markers", showlegend=False, xaxis="x2", yaxis="y2",
                         marker=dict(symbol="circle", size=8, color=col, line=dict(color="white", width=0.8))))
nb = sum(b < a for a, b in d)
fig.add_annotation(text=f"CalPanel<br>closer: {nb} of {len(d)}", x=math.log10(hi / 1.1), y=math.log10(lo * 1.1), xref="x2", yref="y2",
                   xanchor="right", yanchor="bottom", showarrow=False, align="right", font=dict(family=FONT, size=9.5, color=BLACK))
TV = [t for t in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30) if lo <= t <= hi]
TT = [f"{t:g}" for t in TV]
fig.update_layout(xaxis2=dict(range=[math.log10(lo), math.log10(hi)], tickvals=TV, ticktext=TT),
                  yaxis2=dict(range=[math.log10(lo), math.log10(hi)], tickvals=TV, ticktext=TT))

layout(fig, w_mm=180, h_mm=138, l=8, r=10, t=8, b=46)
fig.update_xaxes(title_standoff=6)
fig.update_yaxes(selector=dict(anchor="x"), showline=False, ticks="")
fig.update_layout(yaxis=dict(showline=False, ticks="", tickfont=dict(size=10.5)),
                  legend=dict(orientation="v", x=BX[0] - 0.06, xanchor="left", y=0.33, yanchor="top", tracegroupgap=0,
                              itemsizing="trace", font=dict(family=FONT, size=10.5, color=BLACK)))
letter(fig, "a", 0.0, 0.975)
letter(fig, "b", BX[0] - 0.10, 0.975)
save(fig, OUT, "FigureFindings")
