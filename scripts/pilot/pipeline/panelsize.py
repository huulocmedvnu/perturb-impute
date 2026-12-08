"""Panel size by leave-one-reference-out cross-validation and the one-standard-error rule.
Usage: python3 panelsize.py RESULT_DIR
Reads RESULT_DIR/panelsize/FOLD/bench.tsv (one fold per reference dataset held out as the target, the panel
chosen on the other reference datasets), rows with reference == multi and panel == multi.
For every panel size: the mean ratio over the folds and its standard error (sd / sqrt(number of folds)).
The chosen size k* is the smallest size whose mean is at least the largest mean minus the standard error at the
size with the largest mean.
Writes RESULT_DIR/panel_k.txt (k*) and RESULT_DIR/panelsize.tsv (budget, mean, se, one column per fold, chosen)."""
import csv, glob, math, os, statistics as st, sys


def read_folds(res):
    """ratio[fold][budget] from RESULT_DIR/panelsize/*/bench.tsv"""
    R = {}
    for f in sorted(glob.glob(os.path.join(res, "panelsize", "*", "bench.tsv"))):
        fold = os.path.basename(os.path.dirname(f))
        d = {}
        with open(f) as h:
            for r in csv.DictReader(h, delimiter="\t"):
                if r["reference"] != "multi" or r["panel"] != "multi":
                    continue
                b = int(r["budget"])
                if b in d:
                    raise SystemExit(f"{f}: more than one multi/multi row for budget {b}")
                d[b] = float(r["ratio"])
        if d:
            R[fold] = d
    return R


def curve(R):
    """rows (budget, mean, se, {fold: ratio}) for the budgets present in every fold, and k*"""
    if not R:
        raise SystemExit("no panelsize/*/bench.tsv with multi/multi rows")
    folds = sorted(R)
    budgets = sorted(set.intersection(*[set(R[f]) for f in folds]))
    rows = []
    for b in budgets:
        v = [R[f][b] for f in folds]
        if any(x != x for x in v):
            continue
        sd = st.stdev(v) if len(v) > 1 else 0.0
        rows.append((b, st.mean(v), sd / math.sqrt(len(v)), {f: R[f][b] for f in folds}))
    if not rows:
        raise SystemExit("no panel size with a ratio in every fold")
    top = max(rows, key=lambda r: (r[1], -r[0]))
    k = min(r[0] for r in rows if r[1] >= top[1] - top[2])
    return folds, rows, k, top


def write(res, folds, rows, k, path=None):
    with open(path or os.path.join(res, "panelsize.tsv"), "w") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["budget", "mean", "se"] + folds + ["chosen"])
        for b, m, se, v in rows:
            w.writerow([b, f"{m:.4f}", f"{se:.4f}"] + [f"{v[f]:.4f}" for f in folds] + [int(b == k)])


if __name__ == "__main__":
    res = sys.argv[1]
    folds, rows, k, top = curve(read_folds(res))
    if len(folds) != 5:
        print(f"warning: {len(folds)} folds, expected 5", file=sys.stderr)
    write(res, folds, rows, k)
    with open(os.path.join(res, "panel_k.txt"), "w") as h:
        h.write(f"{k}\n")
    print(f"{len(folds)} folds, {len(rows)} panel sizes, largest mean {top[1]:.3f} at {top[0]} (SE {top[2]:.3f}), k* = {k}")
