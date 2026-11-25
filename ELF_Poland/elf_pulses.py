#!/usr/bin/env python3
"""
elf_pulses.py -- detection and statistics of periodic rectangular pulses (e.g. 2 s ON / 8 s OFF).

Method (per 5-minute file, with PULSE_CONTEXT_S of context taken from the neighbouring files, so that
pulses crossing a file boundary are not lost):
  1. calibrated Bx, By [pT]; one constant offset per day is subtracted (no steps at file joins)
  2. zero-phase low-pass (PULSE_LP_HZ), decimation by PULSE_DEC
  3. de-spiking with a median filter (PULSE_DESPIKE_S): short sferic spikes vanish, steps survive
  4. edge detection: derivative-of-Gaussian filter (sigma PULSE_SIGMA_S) of the detection channel;
     an edge = peak of |derivative| above max(PULSE_MIN_STEP_PT, PULSE_K_SIGMA * noise); the position is
     refined by parabolic interpolation (ms resolution) and converted to UTC with the sample clock FS
  5. pairing: two edges of opposite sign PULSE_LEN_S (+- tolerance) apart with comparable size form one
     pulse (first edge = start, second edge = "falling edge" = end of the ON state); sign independent
  6. phase gate: the falling edge modulo PULSE_PERIOD_S must agree with the dominant phase of the day
  6b. phase-locked slot test: with the phase known, every 10 s slot is tested for the ON-OFF level step
     (robust against sferics that hide an edge); the count of periods = slots with a pulse
  7. statistics, CSV tables and figures (see plot_day / plot_summary)
"""
import csv
import math
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy import signal, ndimage

from elf_core import list_files, read_file


def apply_config(cfg):
    """Make all UPPER_CASE settings of the config module available as globals of this module."""
    globals().update({k: v for k, v in vars(cfg).items() if k.isupper()})


def fmt_t(sec):
    """seconds since midnight -> 'HH:MM:SS.mmm'"""
    ms = int(round(sec * 1000))
    h, r = divmod(ms, 3600000)
    m, r = divmod(r, 60000)
    s, ms = divmod(r, 1000)
    return f'{h:02d}:{m:02d}:{s:02d}.{ms:03d}'


def wrap(x, period):
    """wrap to [-period/2, period/2)"""
    return (x + period / 2.0) % period - period / 2.0


# ---------------------------------------------------------------------------
#                              edge detection
# ---------------------------------------------------------------------------
def detect_edges_day(day_dir):
    """All step edges of one day: list of dicts (t [s since 00:00 UTC], h = signed step of the
    detection channel, hx, hy = signed steps of Bx and By [pT])."""
    files = list_files(day_dir)
    if not files:
        return [], 0, (np.zeros(0),) * 3
    sos = signal.butter(4, PULSE_LP_HZ, 'lowpass', fs=FS, output='sos')
    dec = int(PULSE_DEC)
    fsd = FS / dec
    ctx = int(PULSE_CONTEXT_S * FS)
    sigma = PULSE_SIGMA_S * fsd                                  # samples
    scale = 1.0 / (PULSE_SIGMA_S * math.sqrt(2 * math.pi))       # response peak per pT of step height
    ksize = int(PULSE_DESPIKE_S * fsd) | 1
    cache, offsets, edges, nfiles_ok = {}, None, [], 0
    levels = []
    stride = max(int(round(fsd / PULSE_LEVEL_FS)), 1)
    box = max(int(0.1 * fsd), 1)

    def get(i):
        nonlocal offsets
        if i not in cache:
            d = read_file(files[i][1])
            if d is not None and offsets is None:
                offsets = (d[0].mean(), d[1].mean())
            cache[i] = d
        return cache[i]

    for i in range(len(files)):
        cur = get(i)
        if cur is None:
            continue
        nfiles_ok += 1
        start = files[i][0]
        pieces = []                                              # (t, x, y)
        for j in (i - 1, i, i + 1):
            if j < 0 or j >= len(files) or abs(files[j][0] - start) > FILE_LEN_SEC + 2:
                continue
            d = get(j)
            if d is None:
                continue
            bx, by = d[0] - offsets[0], d[1] - offsets[1]
            t = files[j][0] + np.arange(bx.size) / FS
            if j < i:
                s = max(0, bx.size - ctx); t, bx, by = t[s:], bx[s:], by[s:]
            elif j > i:
                t, bx, by = t[:ctx], bx[:ctx], by[:ctx]
            pieces.append([t, bx, by])
        for k in range(len(pieces) - 1):                         # a file may overrun the next by a few ms
            keep = pieces[k][0] < pieces[k + 1][0][0]
            pieces[k] = [p[keep] for p in pieces[k]]
        T = np.concatenate([p[0] for p in pieces])
        X = np.concatenate([p[1] for p in pieces])
        Y = np.concatenate([p[2] for p in pieces])
        Td = T[::dec]
        g, lv = {}, {}
        for name, arr in (('Bx', X), ('By', Y)):
            a = signal.sosfiltfilt(sos, arr)[::dec]
            a = ndimage.median_filter(a, size=ksize, mode='nearest')
            g[name] = ndimage.gaussian_filter1d(a, sigma, order=1, mode='nearest') * fsd
            lv[name] = ndimage.uniform_filter1d(a, size=box, mode='nearest')[::stride]
        lt = Td[::stride]
        own = (lt >= start) & (lt < start + FILE_LEN_SEC)
        levels.append((lt[own], lv['Bx'][own], lv['By'][own]))
        dd = g[PULSE_CHANNEL]
        noise_h = 1.4826 * np.median(np.abs(dd - np.median(dd))) / scale
        thr = max(PULSE_MIN_STEP_PT, PULSE_K_SIGMA * noise_h)
        ad = np.abs(dd)
        pk, _ = signal.find_peaks(ad, height=thr * scale, distance=max(int(0.6 * fsd), 1))
        for p in pk:
            if p < 1 or p > ad.size - 2:
                continue
            y0, y1, y2 = ad[p - 1], ad[p], ad[p + 1]
            den = y0 - 2 * y1 + y2
            off = 0.5 * (y0 - y2) / den if den != 0 else 0.0
            tt = float(np.interp(p + off, np.arange(Td.size), Td))
            if not (start <= tt < start + FILE_LEN_SEC):
                continue
            edges.append(dict(t=tt, h=float(dd[p] / scale), hx=float(g['Bx'][p] / scale),
                              hy=float(g['By'][p] / scale), noise=float(noise_h)))
        for k in [k for k in cache if k < i - 1]:                # keep the cache small
            del cache[k]
    if levels:
        levels = tuple(np.concatenate([lv_[k] for lv_ in levels]) for k in range(3))
    else:
        levels = (np.zeros(0),) * 3
    return edges, nfiles_ok, levels


# ---------------------------------------------------------------------------
#                                pairing + statistics
# ---------------------------------------------------------------------------
def pair_edges(edges):
    n = len(edges)
    used = [False] * n
    pairs = []
    L, tol, R = PULSE_LEN_S, PULSE_LEN_TOL_S, PULSE_AMP_RATIO
    for i in range(n):
        if used[i]:
            continue
        best = None
        for j in range(i + 1, n):
            dt = edges[j]['t'] - edges[i]['t']
            if dt > L + tol:
                break
            if used[j] or dt < L - tol:
                continue
            hi, hj = edges[i]['h'], edges[j]['h']
            if hi * hj >= 0 or not (1.0 / R <= abs(hj) / abs(hi) <= R):
                continue
            if best is None or abs(dt - L) < abs(best[1] - L):
                best = (j, dt)
        if best is not None:
            used[i] = used[best[0]] = True
            pairs.append((i, best[0]))
    return pairs


def circ_center(phase, period, halfwidth=0.3):
    """Dominant phase of values on a circle of the given period (histogram mode, then circular mean)."""
    if len(phase) == 0:
        return np.nan
    nb = int(round(period / 0.1))
    h, e = np.histogram(phase % period, bins=nb, range=(0, period))
    mode = 0.5 * (e[np.argmax(h)] + e[np.argmax(h) + 1])
    near = np.abs(wrap(phase - mode, period)) <= halfwidth
    ang = 2 * np.pi * phase[near] / period
    return (np.degrees(np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())) % 360.0) / 360.0 * period


def stats(a):
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        return dict(min=np.nan, max=np.nan, mean=np.nan, std=np.nan)
    return dict(min=a.min(), max=a.max(), mean=a.mean(), std=a.std(ddof=1) if a.size > 1 else 0.0)


def slot_scan(levels, res):
    """Phase-locked test of every period slot: ON-OFF level step (median of the ON window minus the mean of
    the medians of the OFF windows before and after) in the detection channel, compared with a null
    distribution measured at control phases inside the OFF interval. Needs >= 3 edge-resolved pulses."""
    t, lx, ly = levels
    if t.size < 100 or res['n_pulses'] < 3:
        return None
    g = res['gate']
    per, L = PULSE_PERIOD_S, float(np.mean(res['length'][g]))
    ps = (res['center'] - L) % per                               # expected start phase
    gd, wo = PULSE_GUARD_S, PULSE_OFFWIN_S
    y = ly if PULSE_CHANNEL == 'By' else lx

    def med(a, b):
        i0, i1 = np.searchsorted(t, [a, b])
        return np.median(y[i0:i1]) if i1 - i0 >= 5 else np.nan

    def level(tau):
        on = med(tau + gd, tau + L - gd)
        return on - 0.5 * (med(tau - gd - wo, tau - gd) + med(tau + L + gd, tau + L + gd + wo))

    k0 = int(math.floor((t[0] - ps) / per)); k1 = int(math.ceil((t[-1] - ps) / per))
    taus = ps + per * np.arange(k0, k1 + 1)
    smin, smax = L + gd + wo + gd, per - gd - wo - L - gd        # control shifts that stay inside the OFF interval
    shifts = np.linspace(smin + 0.15, smax - 0.15, 3) if smax - smin > 0.6 else []
    D = np.array([level(x) for x in taus])
    ctl = np.array([level(x + sh) for x in taus for sh in shifts])
    ctl = ctl[np.isfinite(ctl)]
    sigma = 1.4826 * np.median(np.abs(ctl - np.median(ctl))) if ctl.size > 20 else np.nan
    if not np.isfinite(sigma):
        return None
    thr_l = max(PULSE_SLOT_MIN_PT, PULSE_SLOT_K * sigma)
    thr_s = max(PULSE_SLOT_MIN_PT, PULSE_SLOT_K_STRICT * sigma)
    # polarity of the edge-resolved pulses nearby (the sign of the ON-OFF step may flip during the day)
    vg = (res['dBy'] if PULSE_CHANNEL == 'By' else res['dBx'])[g]
    tg = res['t_start'][g]
    present = np.zeros(taus.size, dtype=bool)
    for k, (tau, d) in enumerate(zip(taus, D)):
        if not np.isfinite(d):
            continue
        near = np.abs(tg - tau) <= PULSE_SIGN_WINDOW_S
        if near.any():
            sg = np.sign(np.median(vg[near]))
            present[k] = abs(d) >= thr_l and np.sign(d) == sg
        else:
            present[k] = abs(d) >= thr_s
        if np.any(np.abs(tg - tau) <= 1.0):                      # an edge-resolved pulse is there for sure
            present[k] = True
    return dict(t=taus, D=D, present=present, sigma=float(sigma), thr=float(thr_l), L=L, phase=ps)


def process_day(day, day_dir):
    edges, nfiles, levels = detect_edges_day(day_dir)
    pr = pair_edges(edges)
    rec = []
    for i, j in pr:
        e1, e2 = edges[i], edges[j]
        vx = 0.5 * (e1['hx'] - e2['hx'])                         # ON minus OFF level, Bx
        vy = 0.5 * (e1['hy'] - e2['hy'])
        axis = math.degrees(math.atan2(vy, vx)) % 180.0          # field axis, from N towards E
        rec.append((e1['t'], e2['t'], e2['t'] - e1['t'], vx, vy,
                    (axis + 90.0 + POL_AZIMUTH_OFFSET_DEG) % 180.0))
    P = np.array(rec, dtype=float).reshape(-1, 6)
    res = dict(day=day, n_edges=len(edges), n_files=nfiles, n_candidates=len(P),
               t_start=P[:, 0], t_end=P[:, 1], length=P[:, 2], dBx=P[:, 3], dBy=P[:, 4], bearing=P[:, 5])
    # ---- phase gate on the falling edge modulo the period ----
    period = PULSE_PERIOD_S
    ph = res['t_end'] % period
    center = circ_center(ph, period) if len(P) >= 3 else (ph[0] if len(P) else np.nan)
    dev = wrap(ph - center, period) if len(P) else np.array([])
    gate = np.abs(dev) <= PULSE_PHASE_GATE_S if len(P) else np.array([], dtype=bool)
    res.update(center=center, dev=dev, gate=gate)
    g = gate
    res['n_pulses'] = int(g.sum())
    res['n_rejected'] = int((~g).sum())
    if g.any():
        off = wrap(center, period) + dev[g]                      # offset to the nearest UTC grid line [s]
        res['first'] = (res['t_start'][g][0], res['t_end'][g][0])
        res['last'] = (res['t_start'][g][-1], res['t_end'][g][-1])
        res['off_stats'] = {k: v * 1e3 for k, v in stats(off).items()}
        res['len_stats'] = {k: v * 1e3 for k, v in stats(res['length'][g]).items()}
        res['off_ms'] = off * 1e3
    else:
        res['first'] = res['last'] = None
        res['off_stats'] = res['len_stats'] = None
        res['off_ms'] = np.array([])
    res['slots'] = slot_scan(levels, res)
    sl = res['slots']
    res['n_periods'] = int(sl['present'].sum()) if sl else res['n_pulses']
    if sl is not None and sl['present'].any():
        tp = sl['t'][sl['present']]
        res['slot_first'], res['slot_last'] = (tp[0], tp[0] + sl['L']), (tp[-1], tp[-1] + sl['L'])
    else:
        res['slot_first'] = res['slot_last'] = None
    return res


# ---------------------------------------------------------------------------
#                                   outputs
# ---------------------------------------------------------------------------
def write_csv(res, outdir):
    g = res['gate']
    with open(os.path.join(outdir, f'pulses_{res["day"]}.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['start_utc', 'end_utc', 'length_ms', 'end_offset_to_10s_grid_ms', 'dBx_pT', 'dBy_pT',
                    'bearing_deg', 'in_phase_gate'])
        for k in range(len(res['t_start'])):
            off = (wrap(res['center'], PULSE_PERIOD_S) + res['dev'][k]) * 1e3
            w.writerow([fmt_t(res['t_start'][k]), fmt_t(res['t_end'][k]), f'{res["length"][k] * 1e3:.1f}',
                        f'{off:.1f}', f'{res["dBx"][k]:.2f}', f'{res["dBy"][k]:.2f}',
                        f'{res["bearing"][k]:.1f}', int(g[k])])


def summary_row(res):
    f, l, o, ln = res['first'], res['last'], res['off_stats'], res['len_stats']
    row = dict(day=res['day'], periods=res['n_periods'], edge_resolved=res['n_pulses'], rejected=res['n_rejected'])
    row['first_start'] = fmt_t(f[0]) if f else ''
    row['first_end'] = fmt_t(f[1]) if f else ''
    row['last_start'] = fmt_t(l[0]) if l else ''
    row['last_end'] = fmt_t(l[1]) if l else ''
    for pre, s in (('fall_off_ms_', o), ('length_ms_', ln)):
        for k in ('min', 'max', 'mean', 'std'):
            row[pre + k] = f'{s[k]:.1f}' if s else ''
    return row


def write_summary_csv(results, path):
    rows = [summary_row(r) for r in results]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def plot_day(res, outpath):
    g = res['gate']
    fig = plt.figure(figsize=PULSE_FIGSIZE)
    gs = GridSpec(3, 3, height_ratios=[1.0, 1.0, 0.85], hspace=0.38, wspace=0.28, figure=fig)
    d = res['day']
    day_s = f'{d[:4]}-{d[4:6]}-{d[6:]}'

    # ---- text panel ----
    ax = fig.add_subplot(gs[0, 0]); ax.axis('off')
    o, ln = res['off_stats'], res['len_stats']
    lines = [f'{day_s}  (UTC)',
             f'detection channel {PULSE_CHANNEL}, LP {PULSE_LP_HZ:g} Hz, fs {FS:.2f} Hz',
             f'expected: {PULSE_LEN_S:g} s ON / {PULSE_PERIOD_S - PULSE_LEN_S:g} s OFF, period {PULSE_PERIOD_S:g} s',
             '',
             f'periods with a pulse (phase-locked count): {res["n_periods"]}',
             f'edge-resolved pulses (timing stats)       : {res["n_pulses"]}',
             f'  candidate pairs {res["n_candidates"]}, rejected by phase gate {res["n_rejected"]}, '
             f'edges {res["n_edges"]}, files {res["n_files"]}']
    if res['slot_first']:
        sf, sl_ = res['slot_first'], res['slot_last']
        lines += [f'first period (slot): start {fmt_t(sf[0])} (nominal)', f'last  period (slot): start {fmt_t(sl_[0])} (nominal)']
    if res['first']:
        f0, l0 = res['first'], res['last']
        lines += ['',
                  'first detected edge-resolved pulse:',
                  f'  start {fmt_t(f0[0])}   falling edge {fmt_t(f0[1])}',
                  'last detected edge-resolved pulse:',
                  f'  start {fmt_t(l0[0])}   falling edge {fmt_t(l0[1])}',
                  '',
                  'falling edge vs 10 s UTC grid (ms):',
                  f'  min {o["min"]:+.1f}  max {o["max"]:+.1f}  mean {o["mean"]:+.1f}  std {o["std"]:.1f}',
                  'pulse length (ms):',
                  f'  min {ln["min"]:.1f}  max {ln["max"]:.1f}  mean {ln["mean"]:.1f}  std {ln["std"]:.1f}']
    else:
        lines += ['', 'no pulses detected']
    ax.text(0.0, 1.0, '\n'.join(lines), va='top', ha='left', family='monospace', fontsize=8.5,
            transform=ax.transAxes)

    def hist(ax, x, xlabel, color, bins=30, title=None):
        if len(x):
            ax.hist(x, bins=bins, color=color, edgecolor='k', lw=0.4)
        ax.set_xlabel(xlabel); ax.set_ylabel('count'); ax.grid(True, alpha=0.3)
        if title:
            ax.set_title(title, fontsize=10)

    # ---- histograms ----
    ax = fig.add_subplot(gs[0, 1])
    hist(ax, res['off_ms'], 'falling edge − nearest 10 s UTC grid line (ms)', 'tab:red',
         title='falling-edge timing')
    if o:
        ax.axvline(o['mean'], color='k', ls='--', lw=1)
    ax = fig.add_subplot(gs[0, 2])
    hist(ax, res['length'][g] * 1e3, 'pulse length (ms)', 'tab:blue', title='pulse length')
    if ln:
        ax.axvline(ln['mean'], color='k', ls='--', lw=1)

    # ---- pulses per hour ----
    ax = fig.add_subplot(gs[1, 0])
    sl = res['slots']
    tstart = sl['t'][sl['present']] if sl else res['t_start'][g]
    hrs = np.clip((tstart // 3600).astype(int), 0, 23)
    ax.bar(np.arange(24) + 0.5, np.bincount(hrs, minlength=24)[:24], width=0.9, color='tab:green',
           edgecolor='k', lw=0.4)
    ax.set_xlim(0, 24); ax.set_xticks(range(0, 25, 4))
    ax.set_xlabel('Time (UTC hours)'); ax.set_ylabel(f'pulses per hour (max {int(3600 / PULSE_PERIOD_S)})')
    ax.set_title('activity during the day', fontsize=10); ax.grid(True, alpha=0.3)

    # ---- amplitude ----
    ax = fig.add_subplot(gs[1, 1])
    if g.any():
        ax.hist(res['dBy'][g], bins=30, alpha=0.7, color='darkred', edgecolor='k', lw=0.4, label='By (E–W)')
        ax.hist(res['dBx'][g], bins=30, alpha=0.7, color='navy', edgecolor='k', lw=0.4, label='Bx (N–S)')
        ax.legend(fontsize=8)
    ax.set_xlabel('pulse amplitude ON − OFF (pT)'); ax.set_ylabel('count'); ax.grid(True, alpha=0.3)
    ax.set_title('amplitude / polarity', fontsize=10)

    # ---- bearing ----
    ax = fig.add_subplot(gs[1, 2])
    hist(ax, res['bearing'][g], 'bearing of the pulse field (° from N, mod 180)', 'tab:purple', bins=36,
         title='direction (field axis + 90°)')
    ax.set_xlim(0, 180)

    # ---- timing vs time of day ----
    ax = fig.add_subplot(gs[2, :])
    if g.any():
        sc = ax.scatter(res['t_end'][g] / 3600.0, res['off_ms'], c=np.abs(res['dBy'][g] + 1j * res['dBx'][g]),
                        s=14, cmap='viridis')
        fig.colorbar(sc, ax=ax, pad=0.01, label='|pulse amplitude| (pT)')
    ax.set_xlim(0, 24); ax.set_xticks(range(0, 25, 2))
    ax.set_xlabel('Time (UTC hours)'); ax.set_ylabel('falling edge − 10 s grid (ms)')
    ax.set_title('timing of the falling edge during the day', fontsize=10); ax.grid(True, alpha=0.3)

    fig.suptitle(f'Rectangular pulses {PULSE_LEN_S:g} s ON / {PULSE_PERIOD_S - PULSE_LEN_S:g} s OFF — {day_s}',
                 fontsize=12)
    fig.savefig(outpath, dpi=PULSE_DPI, bbox_inches='tight')
    plt.close(fig)


def plot_summary(results, outpath):
    """One row per day: count, first/last pulse time, timing and length statistics."""
    days = [r['day'] for r in results]
    x = np.arange(len(days))
    lab = [f'{d[4:6]}-{d[6:]}' for d in days]
    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
    axes[0].bar(x, [r['n_periods'] for r in results], color='tab:green', edgecolor='k', lw=0.4)
    axes[0].set_ylabel('pulses per day'); axes[0].set_title('Pulse statistics per day', fontsize=11)
    for r, xi in zip(results, x):
        if r['first']:
            axes[1].plot([xi, xi], [r['first'][0] / 3600, r['last'][1] / 3600], '-', color='gray')
            axes[1].plot(xi, r['first'][0] / 3600, 'g^', ms=7)
            axes[1].plot(xi, r['last'][1] / 3600, 'rv', ms=7)
            axes[2].errorbar(xi, r['off_stats']['mean'], yerr=r['off_stats']['std'], fmt='o', color='tab:red', capsize=3)
            axes[3].errorbar(xi, r['len_stats']['mean'], yerr=r['len_stats']['std'], fmt='o', color='tab:blue', capsize=3)
    axes[1].set_ylabel('time of day (UTC h)\n▲ first   ▼ last'); axes[1].set_ylim(0, 24)
    axes[2].set_ylabel('falling edge − 10 s grid\nmean ± std (ms)')
    axes[3].set_ylabel('pulse length\nmean ± std (ms)')
    for ax in axes:
        ax.grid(True, alpha=0.3)
    axes[-1].set_xticks(x); axes[-1].set_xticklabels(lab)
    axes[-1].set_xlabel('day (MM-DD)')
    fig.tight_layout()
    fig.savefig(outpath, dpi=PULSE_DPI)
    plt.close(fig)
