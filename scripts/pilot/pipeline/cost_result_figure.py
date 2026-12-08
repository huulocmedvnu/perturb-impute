"""FigureCost: ratio to a second measurement against sequencing cost in the test datasets with cell-level counts.
One panel per test dataset on shared axes. Grey, shallower whole-transcriptome sequencing. Blue, panel of the design.
Red, read-aware panel. Numbers next to the design points give the pilot size. The legend sits in the free grid cell.
Usage: python3 cost_result_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, sys
import plotly.graph_objects as go
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, REF, FONT, rd, layout, axes, letter, save

ARMS = ["shallow", "panel", "panel_cost"]
LEGEND_NAME = {"shallow": "Shallower whole-transcriptome<br>sequencing", "panel": "Proposed method, panel", "panel_cost": "Proposed method, read-cost-<br>weighted panel"}
W_MM, NCOL = 180, 3
ML, MR, MT, MB = 58, 8, 40, 44          # margins in px
HGAP, VGAP = 0.085, 0.2                 # gaps between panels, fraction of the plot area
LABEL_FS = 11                            # pilot-size label font size, px (8.25 pt)


def fnum(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def load(sdir):
    rows = rd(sdir, "cost.tsv")
    data, order, nper = {}, [], {}
    for r in rows:
        d, arm = r.get("screen", ""), r.get("arm", "")
        c, y = fnum(r.get("cost")), fnum(r.get("ratio"))
        if not d or arm not in ARMS or c is None or y is None:
            continue
        if d not in order:
            order.append(d)
        n = fnum(r.get("n_perturbations"))
        if n is not None:
            nper[d] = int(n)
        p = fnum(r.get("n_pilot"))
        data.setdefault(d, {}).setdefault(arm, []).append((100 * c, y, None if p is None else int(p)))
    for d in data:
        for arm in data[d]:
            data[d][arm].sort()
    return data, order, nper


def nice_ceiling(v, step):
    return step * math.ceil(v / step - 1e-9)


def main(sdir, out):
    data, order, nper = load(sdir)
    if not order:
        print("no cost rows"); return
    n = len(order)
    nrow = math.ceil((n + 1) / NCOL)                 # one free cell for the legend
    h_mm = 30 + 68 * nrow
    fig = go.Figure()
    layout(fig, w_mm=W_MM, h_mm=h_mm, l=ML, r=MR, t=MT, b=MB)
    Wpx, Hpx = fig.layout.width - ML - MR, fig.layout.height - MT - MB
    cw = (1 - HGAP * (NCOL - 1)) / NCOL
    rh = (1 - VGAP * (nrow - 1)) / nrow
    cl = lambda v: min(1.0, max(0.0, round(v, 6)))
    dom = lambda i: (cl((i % NCOL) * (cw + HGAP)), cl((i % NCOL) * (cw + HGAP) + cw),
                     cl(1 - (i // NCOL) * (rh + VGAP) - rh), cl(1 - (i // NCOL) * (rh + VGAP)))

    # shared axes so that the panels are comparable
    allc = [p[0] for d in data.values() for a in d.values() for p in a]
    ally = [p[1] for d in data.values() for a in d.values() for p in a]
    xr = [0, max(100, nice_ceiling(max(allc), 10))]
    ymax = max(max(ally), 1.0)
    ystep = 0.5 if ymax > 1.2 else 0.25
    yr = [0, nice_ceiling(ymax * 1.06, 0.1)]
    yt = [round(ystep * k, 2) for k in range(int(yr[1] / ystep + 1e-9) + 1)]

    def to_px(i, x, y):
        x0, x1, y0, y1 = dom(i)
        px = ML + (x0 + (x - xr[0]) / (xr[1] - xr[0]) * (x1 - x0)) * Wpx
        py = MT + (1 - (y0 + (y - yr[0]) / (yr[1] - yr[0]) * (y1 - y0))) * Hpx
        return px, py

    to_paper = lambda px, py: ((px - ML) / Wpx, 1 - (py - MT) / Hpx)
    shown = set()
    label_jobs = []
    for i, d in enumerate(order):
        ax = "" if i == 0 else str(i + 1)
        x0, x1, y0, y1 = dom(i)
        row, col = i // NCOL, i % NCOL
        below_free = (i + NCOL) >= n                  # no panel underneath, so this panel carries the x title
        fig.update_layout(**{f"xaxis{ax}": dict(domain=[x0, x1], anchor=f"y{ax}", range=xr, tickvals=list(range(0, int(xr[1]) + 1, 25)),
                                                title=dict(text="Sequencing cost (%)" if below_free else None, standoff=4)),
                             f"yaxis{ax}": dict(domain=[y0, y1], anchor=f"x{ax}", range=yr, tickvals=yt, tickformat=".1f",
                                                title=dict(text="Replicate-normalised<br>correlation" if col == 0 else None, standoff=4))})
        # second measurement reference
        fig.add_trace(go.Scatter(x=xr, y=[1, 1], mode="lines", xaxis=f"x{ax}", yaxis=f"y{ax}", hoverinfo="skip",
                                 line=dict(color=REF, width=1, dash="dot"), name=METHODS["replicate"][0], legendrank=4,
                                 showlegend="ref" not in shown, legendgroup="ref"))
        shown.add("ref")
        for arm in ARMS:
            pts = data.get(d, {}).get(arm)
            if not pts:
                continue
            _, col_, sym = METHODS[arm]
            fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="lines+markers", xaxis=f"x{ax}", yaxis=f"y{ax}",
                                     name=LEGEND_NAME[arm], legendgroup=arm, showlegend=arm not in shown, legendrank=ARMS.index(arm) + 1,
                                     line=dict(color=col_, width=1.4, dash={"shallow": "dot", "panel": "solid", "panel_cost": "dash"}[arm]),
                                     marker=dict(size=7 if arm == "panel_cost" else 5.5, color=col_, symbol=sym, line=dict(width=0))))
            shown.add(arm)
        label_jobs.append(i)
        lab = DATASETS.get(d, (d,))[0]
        sub = f"<br><span style='color:{REF}'>{nper[d]:,} perturbations</span>" if d in nper else ""
        fig.add_annotation(text=f"{lab}{sub}", x=x0 + 0.01, y=y1, xref="paper", yref="paper", showarrow=False, align="left",
                           xanchor="left", yanchor="bottom", yshift=1, font=dict(family=FONT, size=11, color=BLACK))
        letter(fig, chr(97 + i), x0 - 0.075, y1 - 0.005)

    # pilot-size labels, greedy placement that avoids markers, lines and other labels
    for i in label_jobs:
        d = order[i]
        obst = []
        for arm, pts in data.get(d, {}).items():
            pp = [to_px(i, p[0], p[1]) for p in pts]
            for (ax_, ay_) in pp:
                obst.append((ax_ - 4, ay_ - 4, ax_ + 4, ay_ + 4))
            for (ax_, ay_), (bx, by) in zip(pp, pp[1:]):
                L = max(1, int(math.hypot(bx - ax_, by - ay_) / 2))
                for k in range(L + 1):
                    t = k / L
                    cx, cy = ax_ + t * (bx - ax_), ay_ + t * (by - ay_)
                    obst.append((cx - 1, cy - 1, cx + 1, cy + 1))
        r0, r1 = to_px(i, 1e-9, 1), to_px(i, xr[1], 1)       # reference line
        for k in range(int(r0[0]), int(r1[0]), 2):
            obst.append((k - 1, r0[1] - 0.5, k + 1, r0[1] + 0.5))
        bx0, by1 = to_px(i, xr[0], yr[0]); bx1, by0 = to_px(i, xr[1], yr[1])
        placed, leaders = [], []
        markers = [to_px(i, p[0], p[1]) for pts in data.get(d, {}).values() for p in pts]
        for arm in ["panel", "panel_cost"]:
            for (cx, cy, npil) in data.get(d, {}).get(arm, []):
                if npil is None:
                    continue
                px, py = to_px(i, cx, cy)
                txt = str(npil)
                w, h = 0.58 * LABEL_FS * len(txt) + 4, LABEL_FS + 2
                pref = [(0, -1), (-1, -1), (1, -1), (-1, 0), (1, 0), (0, 1), (-1, 1), (1, 1)] if arm == "panel" else \
                       [(1, 1), (0, 1), (1, 0), (-1, 1), (1, -1), (-1, 0), (0, -1), (-1, -1)]
                best = None
                for dist in (4, 7, 11, 16, 22):
                    for rank, (sx, sy) in enumerate(pref):
                        lx = px + sx * (dist + w / 2 - (2 if sy else 0))
                        ly = py + sy * (dist + h / 2 - 2)
                        box = (lx - w / 2, ly - h / 2, lx + w / 2, ly + h / 2)
                        if box[0] < bx0 + 1 or box[2] > bx1 + 6 or box[1] < by0 - 2 or box[3] > by1 - 1:
                            continue
                        ov = lambda o: not (box[2] <= o[0] or box[0] >= o[2] or box[3] <= o[1] or box[1] >= o[3])
                        bd = lambda m: math.hypot(max(box[0] - m[0], 0, m[0] - box[2]), max(box[1] - m[1], 0, m[1] - box[3]))
                        down = bd((px, py))
                        own = all(bd(m) > 1.6 * down + 2 for m in markers if math.hypot(m[0] - px, m[1] - py) > 0.5)
                        seg = []
                        if dist >= 11:                       # leader line from the marker edge to the label edge
                            L = math.hypot(lx - px, ly - py); ux, uy = (lx - px) / L, (ly - py) / L
                            for k in range(5, int(L - min(w, h) / 2), 2):
                                qx_, qy_ = px + ux * k, py + uy * k
                                seg.append((qx_ - 0.8, qy_ - 0.8, qx_ + 0.8, qy_ + 0.8))
                        segov = lambda o: any(not (q[2] <= o[0] or q[0] >= o[2] or q[3] <= o[1] or q[1] >= o[3]) for q in seg)
                        score = (3 * sum(1 for o in obst if ov(o)) + 100 * sum(1 for o in placed if ov(o))
                                 + 8 * sum(1 for o in obst if segov(o)) + 60 * sum(1 for o in placed + leaders if segov(o))
                                 + 100 * sum(1 for o in leaders if ov(o))
                                 + (0 if own or dist >= 11 else 60) + (4 if dist >= 11 else 0) + 0.4 * dist + 0.2 * rank)
                        if best is None or score < best[0]:
                            best = (score, lx, ly, box, dist, seg)
                if best is None:
                    continue
                placed.append(best[3]); leaders.extend(best[5])
                qx, qy = to_paper(px, py)
                lead = best[4] >= 11
                fig.add_annotation(text=txt, x=qx, y=qy, xref="paper", yref="paper", ax=best[1] - px, ay=best[2] - py,
                                   axref="pixel", ayref="pixel", showarrow=True, arrowhead=0, standoff=3.5, startstandoff=0,
                                   arrowwidth=0.6, arrowcolor=METHODS[arm][1] if lead else "rgba(0,0,0,0)",
                                   xanchor="center", yanchor="middle", font=dict(family=FONT, size=LABEL_FS, color=BLACK))

    axes(fig)
    # legend and key in the free cell
    fx0, fx1, fy0, fy1 = dom(n)
    fig.update_layout(legend=dict(x=fx0 + 0.02, y=fy1, xanchor="left", yanchor="top", tracegroupgap=2, itemwidth=30,
                                  font=dict(family=FONT, size=11, color=BLACK), bgcolor="rgba(0,0,0,0)"))
    save(fig, out, "FigureCost")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
