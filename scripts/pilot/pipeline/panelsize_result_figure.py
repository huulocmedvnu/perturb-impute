"""FigurePanelSize: ratio to a second measurement against panel size, one reference dataset held out at a time.
Thick line with standard errors, mean over the held-out reference datasets. Thin grey lines, single held-out reference datasets,
labelled at their right end. Dashed line, largest mean minus its standard error. Open marker and dotted drop line, the size
chosen by the one-standard-error rule.
Usage: python3 panelsize_result_figure.py SUMMARY_DIR OUT_DIR"""
import math, sys
import plotly.graph_objects as go
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, FONT, rd, numbers, layout, axes, save

ML, MR, MT, MB = 62, 92, 14, 46      # right margin holds the end labels of the thin lines
LABEL_FS = 11


def fnum(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def log_ticks(lo, hi):
    """1, 2, 5 steps inside [lo, hi], plus both ends when they are not too close to a step on the log scale."""
    t = []
    for e in range(int(math.floor(math.log10(lo))), int(math.ceil(math.log10(hi))) + 1):
        for m in (1, 2, 5):
            v = m * 10 ** e
            if lo <= v <= hi:
                t.append(v)
    for end in (lo, hi):
        if all(abs(math.log10(end) - math.log10(v)) > 0.12 for v in t):
            t.append(end)
    return sorted(t)


def main(sdir, out):
    N = numbers(sdir)
    rows = [r for r in rd(sdir, "panelsize.tsv") if fnum(r.get("budget")) is not None]
    rows.sort(key=lambda r: fnum(r["budget"]))
    if not rows:
        print("no panel size rows"); return
    folds = [c for c in rows[0] if c not in ("budget", "mean", "se", "chosen")]
    x = [fnum(r["budget"]) for r in rows]
    mean = [fnum(r.get("mean")) for r in rows]
    se = [fnum(r.get("se")) or 0.0 for r in rows]

    fig = go.Figure()
    layout(fig, w_mm=180, h_mm=92, l=ML, r=MR, t=MT, b=MB)
    Wpx, Hpx = fig.layout.width - ML - MR, fig.layout.height - MT - MB

    # threshold of the one-standard-error rule and the chosen size
    ok = [(xi, m, s) for xi, m, s in zip(x, mean, se) if m is not None]
    top = max(ok, key=lambda t: (t[1], -t[0])) if ok else None
    thr = fnum(N.get("panelsize_threshold"))
    if thr is None and top:
        thr = top[1] - top[2]
    chosen = next((fnum(r["budget"]) for r in rows if str(r.get("chosen", "")).strip() in ("1", "1.0", "True", "true")), None)
    if chosen is None:
        chosen = fnum(N.get("panel_k"))
    if chosen is None and thr is not None:
        chosen = next((xi for xi, m, _ in ok if m >= thr), None)
    cm = next((m for xi, m, _ in ok if xi == chosen), None)

    # axis ranges from the data
    vals = [v for r in rows for c in folds for v in [fnum(r.get(c))] if v is not None]
    vals += [m + s for _, m, s in ok] + [m - s for _, m, s in ok] + ([thr] if thr is not None else [])
    ylo, yhi = min(0.0, min(vals)), max(vals)
    ystep = 0.2 if yhi - ylo > 0.6 else 0.1
    yr = [ylo, ystep * math.ceil(yhi / ystep + 0.15)]
    lx0, lx1 = math.log10(x[0]), math.log10(x[-1])
    pad = 0.04 * (lx1 - lx0)
    xr = [lx0 - pad, lx1 + pad]

    # thin lines, single held-out reference datasets, labelled at the right end
    ends = []
    for fo in folds:
        pts = [(xi, fnum(r.get(fo))) for xi, r in zip(x, rows) if fnum(r.get(fo)) is not None]
        if not pts:
            continue
        fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="lines", showlegend=False, hoverinfo="skip",
                                 line=dict(color=GREY, width=0.9)))
        ends.append([pts[-1][1], DATASETS.get(fo, (fo,))[0], pts[-1][0]])
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", line=dict(color=GREY, width=0.9),
                             name="Held-out reference dataset"))

    # mean with standard errors
    col = METHODS["method"][1]
    fig.add_trace(go.Scatter(x=[p[0] for p in ok], y=[p[1] for p in ok], mode="lines+markers", name="Mean and standard error",
                             line=dict(color=col, width=2.2), marker=dict(size=5.5, color=col),
                             error_y=dict(type="data", array=[p[2] for p in ok], color=col, thickness=1, width=2.5)))

    if thr is not None:
        fig.add_trace(go.Scatter(x=[10 ** xr[0], 10 ** xr[1]], y=[thr, thr], mode="lines", name="Largest mean minus its standard error",
                                 line=dict(color=BLACK, width=0.9, dash="dash"), hoverinfo="skip"))
    if chosen is not None and cm is not None:
        fig.add_shape(type="line", x0=chosen, x1=chosen, y0=yr[0], y1=cm, xref="x", yref="y",
                      line=dict(color=BLACK, width=0.9, dash="dot"), layer="below")
        fig.add_trace(go.Scatter(x=[chosen], y=[cm], mode="markers", name="Selected size (one-standard-error rule)",
                                 marker=dict(symbol="circle-open", size=13, color=BLACK, line=dict(width=1.6, color=BLACK))))
        fig.add_annotation(text=f"{int(chosen):,} genes", x=math.log10(chosen), y=yr[0], xref="x", yref="y", showarrow=False,
                           xanchor="left", yanchor="bottom", xshift=3, yshift=3, font=dict(family=FONT, size=11, color=BLACK))

    # end labels, spread vertically so that they do not overlap
    ypx = lambda v: (v - yr[0]) / (yr[1] - yr[0]) * Hpx
    gap = LABEL_FS + 2.5
    ends.sort(key=lambda e: e[0])
    pos = [ypx(e[0]) for e in ends]
    for _ in range(200):
        moved = False
        for k in range(1, len(pos)):
            if pos[k] - pos[k - 1] < gap:
                d = (gap - (pos[k] - pos[k - 1])) / 2
                pos[k - 1] -= d; pos[k] += d; moved = True
        if not moved:
            break
    for e, p in zip(ends, pos):
        yv = yr[0] + p / Hpx * (yr[1] - yr[0])
        fe = (math.log10(e[2]) - xr[0]) / (xr[1] - xr[0])
        fig.add_shape(type="line", xref="paper", yref="y", x0=fe + 4 / Wpx, y0=e[0], x1=1 + 10 / Wpx, y1=yv,
                      line=dict(color=GREY, width=0.6))
        fig.add_annotation(text=e[1], x=1, y=yv, xref="paper", yref="y", showarrow=False, xanchor="left", yanchor="middle",
                           xshift=12, font=dict(family=FONT, size=LABEL_FS, color=BLACK))

    fig.update_xaxes(type="log", range=xr, tickvals=log_ticks(x[0], x[-1]), tickformat=",d", title=dict(text="Panel size (genes)", standoff=6))
    fig.update_yaxes(range=yr, tickvals=[round(ylo + ystep * k, 2) for k in range(int((yr[1] - ylo) / ystep + 1e-9) + 1)],
                     tickformat=".1f", title=dict(text="Replicate-normalised correlation", standoff=6))
    axes(fig)
    fig.update_layout(legend=dict(x=0.02, y=1.0, xanchor="left", yanchor="top", bgcolor="rgba(255,255,255,0.9)",
                                  font=dict(family=FONT, size=11, color=BLACK), traceorder="normal"))
    save(fig, out, "FigurePanelSize")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
