#!/usr/bin/env python3
"""
compare_dated_plots.py

Walks a folder tree, finds PNG plots whose names differ only by a date
(e.g. spectra_20261118.png, spectra_20261119.png), and for every subfolder
builds one combined figure per pair: older LEFT, newer RIGHT.

Optionally it also *reads the curves out of the PNGs* (no pixel-by-pixel diff):
  - finds the axes frame, picks out coloured curves, traces them column by column
  - matches curves between the two images by colour
  - overlays them and reports level shift, RMS difference, correlation,
    x-shift (cross-correlation) and the point of largest deviation.

Install:  pip install numpy pillow matplotlib

Two modes
  1) one root:   pairs plots of the SAME folder that differ only by date (older left, newer right)
  2) two roots:  --vs OTHER_ROOT  pairs same-named plots of the same-named subfolders in the two
                 roots (first root left, --vs root right); dates must match (or be within --date-tol days)

Examples
  python compare_dated_plots.py D:\\egzotakert --vs D:\\egzotakert_teto -o D:\\cmp
  python compare_dated_plots.py D:\\plots
  python compare_dated_plots.py D:\\plots -o D:\\compare --mode latest
  python compare_dated_plots.py D:\\plots --xlim 0 1500 --ylim 1e-3 1e2 --ylog
  python compare_dated_plots.py D:\\plots --no-traces          # side-by-side only
  python compare_dated_plots.py D:\\plots --box 95 60 1020 640  # axes frame in pixels

Caveat: curve values are only physically meaningful if --xlim/--ylim match the
axes of BOTH plots (fixed axis limits). With autoscaled axes the numbers are
in normalised 0..1 plot units.
"""
import argparse
import csv
import os
import re
from collections import defaultdict
from datetime import date
from pathlib import Path

import numpy as np
from PIL import Image
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex

# --------------------------------------------------------------------------
# filename handling
# --------------------------------------------------------------------------
PATTERNS = [
    # YYYYMMDD, YYYY-MM-DD, YYYY_MM_DD, YYYY.MM.DD
    (re.compile(r"(?<!\d)(20\d{2})[-_.]?(0[1-9]|1[0-2])[-_.]?(0[1-9]|[12]\d|3[01])(?!\d)"), (0, 1, 2)),
    # DD-MM-YYYY, DD.MM.YYYY, DD_MM_YYYY
    (re.compile(r"(?<!\d)(0[1-9]|[12]\d|3[01])[-_.](0[1-9]|1[0-2])[-_.](20\d{2})(?!\d)"), (2, 1, 0)),
    # YYMMDD
    (re.compile(r"(?<!\d)(\d{2})(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?!\d)"), (0, 1, 2)),
]


def parse_name(stem):
    """Return (date, key) where key is the stem with the date replaced by {date}."""
    for rx, (iy, im, idd) in PATTERNS:
        m = rx.search(stem)
        if not m:
            continue
        g = [int(x) for x in m.groups()]
        y, mo, d = g[iy], g[im], g[idd]
        if y < 100:
            y += 2000
        try:
            dt = date(y, mo, d)
        except ValueError:
            continue
        return dt, stem[: m.start()] + "{date}" + stem[m.end():]
    return None, stem


def scan(root, out_dir, any_size, allow_undated=False):
    """Group PNGs per (folder, name-key[, image size]); returns dict -> list of (date, path)."""
    groups = defaultdict(list)
    skipped = 0
    for dirpath, dirs, files in os.walk(root):
        dp = Path(dirpath)
        dirs[:] = [d for d in dirs if (dp / d).resolve() != out_dir]
        for f in files:
            if not f.lower().endswith(".png"):
                continue
            p = dp / f
            dt, key = parse_name(p.stem)
            if dt is None and not allow_undated:
                skipped += 1
                continue
            size = None if any_size else Image.open(p).size
            groups[(dp.relative_to(root), key, size)].append((dt, p))
    for k in groups:
        groups[k].sort(key=lambda t: (t[0] or date.min, t[1].name))
    return groups, skipped


def make_pairs(items, mode):
    if len(items) < 2:
        return []
    if mode == "consecutive":
        return list(zip(items, items[1:]))
    if mode == "first-last":
        return [(items[0], items[-1])]
    if mode == "latest":
        return [(it, items[-1]) for it in items[:-1]]
    raise ValueError(mode)


def cross_pairs(ia, ib, tol_days=0):
    """Pair items of two roots: same date (or within tol_days); undated pair only with undated."""
    pairs, used = [], set()
    for da, pa in ia:
        best, bd = None, None
        for j, (db, pb) in enumerate(ib):
            if j in used:
                continue
            if da is None or db is None:
                d = 0 if (da is None and db is None) else None
            else:
                d = abs((da - db).days)
            if d is None or d > tol_days:
                continue
            if bd is None or d < bd:
                best, bd = j, d
        if best is not None:
            used.add(best)
            pairs.append(((da, pa), ib[best]))
    return pairs


def ds(d):
    return "no date" if d is None else d.isoformat()


def dfile(d):
    return "nodate" if d is None else f"{d:%Y%m%d}"


# --------------------------------------------------------------------------
# axis calibration (pixel fraction -> data)
# --------------------------------------------------------------------------
class Calib:
    def __init__(self, xlim=None, ylim=None, xlog=False, ylog=False):
        self.xlog, self.ylog = bool(xlim) and xlog, bool(ylim) and ylog
        self._x = self._span(xlim, self.xlog)
        self._y = self._span(ylim, self.ylog)
        self.calibrated_x, self.calibrated_y = bool(xlim), bool(ylim)

    @staticmethod
    def _span(lim, log):
        if not lim:
            return 0.0, 1.0
        lo, hi = float(lim[0]), float(lim[1])
        return (np.log10(lo), np.log10(hi)) if log else (lo, hi)

    def x_plot(self, f):
        lo, hi = self._x
        return lo + np.asarray(f) * (hi - lo)

    def y_plot(self, f):
        lo, hi = self._y
        return lo + np.asarray(f) * (hi - lo)

    def x_data(self, f):
        v = self.x_plot(f)
        return 10 ** v if self.xlog else v

    def y_data(self, p):
        return 10 ** np.asarray(p) if self.ylog else np.asarray(p)

    @property
    def xspan(self):
        return self._x[1] - self._x[0]


# --------------------------------------------------------------------------
# curve extraction from a PNG
# --------------------------------------------------------------------------
def longest_runs(mask, axis):
    """Longest consecutive True run for every row (axis=1) or column (axis=0)."""
    m = mask if axis == 1 else mask.T
    out = np.zeros(m.shape[0], dtype=int)
    for i, row in enumerate(m):
        if not row.any():
            continue
        d = np.diff(np.concatenate(([0], row.astype(np.int8), [0])))
        s, e = np.where(d == 1)[0], np.where(d == -1)[0]
        out[i] = (e - s).max()
    return out


def find_box(arr, dark=90, frac=0.4):
    """Locate the axes frame as the outermost long dark horizontal/vertical lines."""
    h, w = arr.shape[:2]
    dm = arr.max(axis=2) < dark
    if dm.mean() > 0.4:  # dark theme or filled background -> give up
        return None
    rows = np.where(longest_runs(dm, 1) > frac * w)[0]
    cols = np.where(longest_runs(dm, 0) > frac * h)[0]
    if len(rows) < 2 or len(cols) < 2:
        return None
    return int(cols.min()), int(rows.min()), int(cols.max()), int(rows.max())


def _is_antialias(m, c):
    """True if colour m looks like curve colour c blended with the white background."""
    v = c - 255.0
    u = m - 255.0
    vv = float(np.dot(v, v))
    if vv < 1:
        return False
    t = float(np.dot(u, v)) / vv
    return 0.0 < t < 1.0 and np.linalg.norm(u - t * v) < 30


def extract_series(arr, box, sat=60, min_px=30, include_dark=False, max_series=6):
    """Return list of dicts {color, x (0..1 along axis), yf (0..1 up), n}."""
    x0, y0, x1, y1 = box
    ix0, iy0, ix1, iy1 = x0 + 3, y0 + 3, x1 - 3, y1 - 3
    sub = arr[iy0: iy1 + 1, ix0: ix1 + 1].astype(int)
    mx, mn = sub.max(axis=2), sub.min(axis=2)
    sel = (mx - mn) > sat
    if include_dark:
        sel |= mx < 70
    ys, xs = np.nonzero(sel)
    if len(ys) == 0:
        return []
    cols = sub[ys, xs]
    q = cols // 40
    codes = q[:, 0] * 49 + q[:, 1] * 7 + q[:, 2]
    uniq, inv, cnt = np.unique(codes, return_inverse=True, return_counts=True)
    sums = np.zeros((len(uniq), 3))
    np.add.at(sums, inv, cols)
    means = sums / cnt[:, None]

    order = np.argsort(-cnt)
    top = cnt[order[0]]
    clusters = []
    for b in order:
        if cnt[b] < max(min_px, 0.05 * top):
            break
        for c in clusters:
            if np.linalg.norm(means[b] - c["color"]) < 70 or _is_antialias(means[b], c["color"]):
                c["bins"].append(b)
                break
        else:
            clusters.append({"color": means[b], "bins": [b]})
    clusters = clusters[:max_series]

    W = sub.shape[1]
    abs_x = ix0 + np.arange(W)
    xfrac = (abs_x - x0) / float(x1 - x0)
    series = []
    for c in clusters:
        m = np.isin(inv, c["bins"])
        sx, sy = xs[m], ys[m]
        o = np.argsort(sx, kind="stable")
        sx, sy = sx[o], sy[o]
        y = np.full(W, np.nan)
        u, start = np.unique(sx, return_index=True)
        for col, grp in zip(u, np.split(sy, start[1:])):
            y[col] = np.median(grp)
        yfrac = (y1 - (iy0 + y)) / float(y1 - y0)
        series.append({"color": c["color"] / 255.0, "x": xfrac, "yf": yfrac, "n": int(m.sum())})
    return series


def match_series(sa, sb, max_dist=90 / 255.0):
    """Greedy colour matching of series between two images."""
    used, pairs = set(), []
    for a in sa:
        best, bd = None, 1e9
        for j, b in enumerate(sb):
            if j in used:
                continue
            d = np.linalg.norm(a["color"] - b["color"])
            if d < bd:
                best, bd = j, d
        if best is not None and bd < max_dist:
            used.add(best)
            pairs.append((a, sb[best]))
    return pairs


def compare_series(xa, ya, xb, yb, n=1000, max_shift=0.05, gap=0.02):
    """Resample both traces on a common grid (plot space) and compute metrics."""
    grid = np.linspace(0, 1, n)

    def resample(x, y):
        m = ~np.isnan(y)
        if m.sum() < 5:
            return np.full(n, np.nan)
        xm, ym = x[m], y[m]
        out = np.interp(grid, xm, ym)
        j = np.clip(np.searchsorted(xm, grid), 1, len(xm) - 1)
        dist = np.minimum(np.abs(grid - xm[j - 1]), np.abs(grid - xm[j]))
        out[(grid < xm.min()) | (grid > xm.max()) | (dist > gap)] = np.nan
        return out

    ra, rb = resample(xa, ya), resample(xb, yb)
    ok = ~np.isnan(ra) & ~np.isnan(rb)
    if ok.sum() < 20:
        return None
    d = rb - ra
    dd = d[ok]
    corr = np.nan
    if ra[ok].std() > 0 and rb[ok].std() > 0:
        corr = float(np.corrcoef(ra[ok], rb[ok])[0, 1])

    a0 = np.where(ok, ra - np.nanmean(ra[ok]), 0.0)
    b0 = np.where(ok, rb - np.nanmean(rb[ok]), 0.0)
    k = int(max_shift * n)
    best_s, best_c = 0, -2
    for s in range(-k, k + 1):
        if s >= 0:
            sa_, sb_ = a0[: n - s], b0[s:]
        else:
            sa_, sb_ = a0[-s:], b0[: n + s]
        den = np.linalg.norm(sa_) * np.linalg.norm(sb_) + 1e-12
        c = float(np.dot(sa_, sb_) / den)
        if c > best_c:
            best_s, best_c = s, c

    im = int(np.argmax(np.abs(dd)))
    return {
        "grid": grid, "ra": ra, "rb": rb, "d": d, "ok": ok,
        "overlap_pct": 100.0 * ok.mean(),
        "mean_shift": float(dd.mean()),
        "rms": float(np.sqrt((dd ** 2).mean())),
        "corr": corr,
        "x_shift_frac": best_s / float(n),
        "max_diff": float(dd[im]),
        "x_at_max_frac": float(grid[ok][im]),
        "peak_a_frac": float(grid[ok][np.argmax(ra[ok])]),
        "peak_b_frac": float(grid[ok][np.argmax(rb[ok])]),
    }


# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
def build_figure(pa, pb, da, db, title, traces, calib, out_path, la="older", lb="newer"):
    ia, ib = Image.open(pa), Image.open(pb)
    if traces is None:
        fig, axs = plt.subplots(1, 2, figsize=(16, 6.5))
        ax_a, ax_b = axs
    else:
        fig = plt.figure(figsize=(16, 11.5))
        gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1])
        ax_a, ax_b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
        ax_o, ax_d = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    ax_a.imshow(ia)
    ax_a.set_title(f"{ds(da)}  ({la})\n{pa.name}", fontsize=10)
    ax_b.imshow(ib)
    ax_b.set_title(f"{ds(db)}  ({lb})\n{pb.name}", fontsize=10)
    ax_a.axis("off")
    ax_b.axis("off")

    if traces is not None:
        lines = []
        for k, (a, b, res) in enumerate(traces, start=1):
            col = np.clip(b["color"], 0, 1)
            ax_o.plot(calib.x_data(a["x"]), calib.y_data(calib.y_plot(a["yf"])),
                      "--", color=col, alpha=0.85, lw=1.3, label=f"older s{k}" if k == 1 else None)
            ax_o.plot(calib.x_data(b["x"]), calib.y_data(calib.y_plot(b["yf"])),
                      "-", color=col, lw=1.3, label=f"newer s{k}" if k == 1 else None)
            if res is not None:
                ax_d.plot(calib.x_data(res["grid"]), np.where(res["ok"], res["d"], np.nan),
                          color=col, lw=1.2)
                xs = res["x_shift_frac"] * calib.xspan
                lines.append(f"s{k} ({to_hex(col)}): RMS {res['rms']:.3g}  mean shift {res['mean_shift']:+.3g}  "
                             f"r {res['corr']:.3f}  x-shift {xs:+.3g}")
        if calib.xlog:
            ax_o.set_xscale("log")
            ax_d.set_xscale("log")
        if calib.ylog:
            ax_o.set_yscale("log")
        ax_o.set_title(f"extracted curves: {la} dashed, {lb} solid", fontsize=10)
        ydiff = "decades (log10)" if calib.ylog else ("data units" if calib.calibrated_y else "normalised units")
        ax_d.set_title(f"{lb} - {la}, in {ydiff}", fontsize=10)
        ax_d.axhline(0, color="k", lw=0.6)
        ax_o.grid(alpha=0.3, which="both")
        ax_d.grid(alpha=0.3, which="both")
        if not calib.calibrated_x:
            ax_o.set_xlabel("x (fraction of axis width)")
            ax_d.set_xlabel("x (fraction of axis width)")
        if lines:
            ax_d.text(0.01, 0.02, "\n".join(lines), transform=ax_d.transAxes, fontsize=8,
                      va="bottom", family="monospace",
                      bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=110)
    plt.close(fig)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def trace_image(path, args):
    arr = np.asarray(Image.open(path).convert("RGB"))
    box = tuple(args.box) if args.box else find_box(arr)
    if box is None:
        return None
    return extract_series(arr, box, args.sat, args.min_px, args.include_dark, args.max_series)


def main():
    ap = argparse.ArgumentParser(description="Pair dated PNG plots per subfolder (or across two roots), combine and compare curves")
    ap.add_argument("root", help="top folder to scan (all subfolders are visited)")
    ap.add_argument("--vs", metavar="ROOT2", help="second top folder: compare ROOT (left) against ROOT2 (right)")
    ap.add_argument("--date-tol", type=int, default=0, help="with --vs: max days between dates of paired plots (default 0)")
    ap.add_argument("-o", "--out", default="compare_out", help="output folder (subfolder layout is mirrored)")
    ap.add_argument("--mode", choices=["consecutive", "first-last", "latest"], default="consecutive",
                    help="single-root mode. consecutive: d1|d2, d2|d3 ...; first-last: oldest|newest; latest: every older one | newest")
    ap.add_argument("--any-size", action="store_true", help="also pair plots with different pixel sizes (always on with --vs)")
    ap.add_argument("--no-traces", action="store_true", help="only side-by-side images, no curve extraction")
    ap.add_argument("--xlim", type=float, nargs=2, metavar=("LO", "HI"), help="x axis limits of the plots")
    ap.add_argument("--ylim", type=float, nargs=2, metavar=("LO", "HI"), help="y axis limits of the plots")
    ap.add_argument("--xlog", action="store_true", help="x axis is logarithmic (needs --xlim)")
    ap.add_argument("--ylog", action="store_true", help="y axis is logarithmic (needs --ylim)")
    ap.add_argument("--box", type=int, nargs=4, metavar=("X0", "Y0", "X1", "Y1"),
                    help="axes frame in pixels if auto-detection fails")
    ap.add_argument("--sat", type=int, default=60, help="min colour saturation for curve pixels (default 60)")
    ap.add_argument("--min-px", type=int, default=30, help="min pixels for a curve colour")
    ap.add_argument("--include-dark", action="store_true", help="treat black/dark curves as data too")
    ap.add_argument("--max-series", type=int, default=6)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    out_dir = Path(args.out).resolve()
    calib = Calib(args.xlim, args.ylim, args.xlog, args.ylog)

    jobs = []  # (rel folder, key, pairs, n files)
    if args.vs:
        root2 = Path(args.vs).resolve()
        la, lb = root.name, root2.name
        ga, sk1 = scan(root, out_dir, True, True)
        gb, sk2 = scan(root2, out_dir, True, True)
        only_a = [k for k in ga if k not in gb]
        only_b = [k for k in gb if k not in ga]
        print(f"{la}: {len(ga)} name groups, {lb}: {len(gb)} name groups, "
              f"{len(only_a)} only in {la}, {len(only_b)} only in {lb}")
        for k in sorted(only_a, key=lambda k: (str(k[0]), k[1]))[:10]:
            print(f"   only in {la}: {k[0]}/{k[1]}")
        for k in sorted(only_b, key=lambda k: (str(k[0]), k[1]))[:10]:
            print(f"   only in {lb}: {k[0]}/{k[1]}")
        for k in sorted(set(ga) & set(gb), key=lambda k: (str(k[0]), k[1])):
            pairs = cross_pairs(ga[k], gb[k], args.date_tol)
            jobs.append((k[0], k[1], pairs, len(ga[k])))
            unmatched = len(ga[k]) - len(pairs)
            if unmatched:
                print(f"   {k[0]}/{k[1]}: {unmatched} plot(s) in {la} without a partner in {lb} (see --date-tol)")
    else:
        la, lb = "older", "newer"
        groups, skipped = scan(root, out_dir, args.any_size)
        print(f"{len(groups)} name groups found, {skipped} PNGs without a date in the name were ignored")
        for (rel, key, _size), items in sorted(groups.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
            jobs.append((rel, key, make_pairs(items, args.mode), len(items)))

    rows = []
    n_fig = 0
    for rel, key, pairs, nitems in jobs:
        if not pairs:
            continue
        key_clean = re.sub(r"[\\/:*?\"<>|]", "_", key.replace("{date}", "")).strip("_-. ") or "plot"
        print(f"[{rel}] {key_clean}: {nitems} files -> {len(pairs)} pair(s)")
        cache = {}
        for (d1, p1), (d2, p2) in pairs:
            traces, series_rows = None, []
            if not args.no_traces:
                for p in (p1, p2):
                    if p not in cache:
                        cache[p] = trace_image(p, args)
                sa, sb = cache[p1], cache[p2]
                if sa is None or sb is None:
                    print("   axes frame not found -> side-by-side only (try --box)")
                else:
                    traces = []
                    for a, b in match_series(sa, sb):
                        ya, yb = calib.y_plot(a["yf"]), calib.y_plot(b["yf"])
                        res = compare_series(a["x"], ya, b["x"], yb)
                        traces.append((a, b, res))
                        if res is not None:
                            series_rows.append({
                                "series_color": to_hex(np.clip(b["color"], 0, 1)),
                                "overlap_pct": round(res["overlap_pct"], 1),
                                "mean_shift_right_minus_left": round(res["mean_shift"], 5),
                                "rms": round(res["rms"], 5),
                                "corr": round(res["corr"], 4) if not np.isnan(res["corr"]) else "",
                                "x_shift_plot_units": round(res["x_shift_frac"] * calib.xspan, 5),
                                "max_diff": round(res["max_diff"], 5),
                                "x_at_max_diff": round(float(calib.x_data(res["x_at_max_frac"])), 5),
                                "peak_x_left": round(float(calib.x_data(res["peak_a_frac"])), 5),
                                "peak_x_right": round(float(calib.x_data(res["peak_b_frac"])), 5),
                            })
                    if not traces:
                        print("   no matching curves found -> side-by-side only")
                        traces = None

            name = f"{key_clean}_{dfile(d1)}_vs_{dfile(d2)}.png"
            out_path = out_dir / rel / name
            title = f"{key_clean}: {la} {ds(d1)}  |  {lb} {ds(d2)}" if args.vs else f"{key_clean}: {ds(d1)} -> {ds(d2)}"
            build_figure(p1, p2, d1, d2, title, traces, calib, out_path, la, lb)
            n_fig += 1
            base = {"folder": str(rel), "plot": key_clean,
                    "left_file": str(p1.relative_to(root)),
                    "right_file": str(p2.relative_to(root2)) if args.vs else p2.name,
                    "left_date": ds(d1), "right_date": ds(d2),
                    "figure": str(Path(rel) / name)}
            if series_rows:
                for sr in series_rows:
                    rows.append({**base, **sr})
            else:
                rows.append(base)

    if rows:
        fields = []
        for r in rows:
            for k in r:
                if k not in fields:
                    fields.append(k)
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(out_dir / "comparison_summary.csv", "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        print(f"\n{n_fig} figure(s) and comparison_summary.csv written to {out_dir}")
    else:
        print("Nothing to compare (check that folder and file names match between the two roots).")


if __name__ == "__main__":
    main()
