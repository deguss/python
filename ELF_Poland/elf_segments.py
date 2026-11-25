#!/usr/bin/env python3
"""
elf_segments.py -- plot the raw time signal of chosen time segments (Bx, By, optional total H and a
hodograph Bx-vs-By), e.g. the 50 Hz waveform of 0.2 s, a transient, or 60 s of the ELF band.

The segment may start anywhere (UTC) and may span several 5-minute files; the files are read with the
same reader / calibration as the daily analysis, joined on a common time axis and (optionally) filtered
zero-phase before the segment is cut out.  Settings come from the config module (SEGMENTS, SEG_*),
see run_segments.py.
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy import signal

from elf_core import list_files, read_file, design_filter, DAY_RE


def apply_config(cfg):
    """Make all UPPER_CASE settings of the config module available as globals of this module."""
    globals().update({k: v for k, v in vars(cfg).items() if k.isupper()})


def parse_time(s):
    return np.datetime64(str(s).strip().replace('T', ' '), 'ms')


def segment_filter(spec):
    """spec: None (raw) | 'config' (HP/LP/notch of the config) | dict with any of
    hp=f, lp=f, bp=(lo, hi), notch=(f0, bandwidth), order=n  [Hz].  Returns (sos or None, text)."""
    if spec is None:
        return None, 'raw (DC removed)'
    if spec == 'config':
        sos = design_filter()
        return sos, 'config filter, zero-phase' if sos is not None else 'raw (DC removed)'
    order = spec.get('order', 4)
    secs, desc = [], []
    if 'hp' in spec:
        secs.append(signal.butter(order, spec['hp'], 'highpass', fs=FS, output='sos'))
        desc.append(f'HP {spec["hp"]:g} Hz')
    if 'lp' in spec:
        secs.append(signal.butter(order, spec['lp'], 'lowpass', fs=FS, output='sos'))
        desc.append(f'LP {spec["lp"]:g} Hz')
    if 'bp' in spec:
        lo, hi = spec['bp']
        secs.append(signal.butter(order, [lo, hi], 'bandpass', fs=FS, output='sos'))
        desc.append(f'BP {lo:g}–{hi:g} Hz')
    if 'notch' in spec:
        f0, bw = spec['notch']
        b, a = signal.iirnotch(f0, f0 / bw, fs=FS)
        secs.append(signal.tf2sos(b, a))
        desc.append(f'notch {f0:g} Hz')
    if not secs:
        return None, 'raw (DC removed)'
    return np.vstack(secs), ', '.join(desc) + ' (zero-phase)'


def load_window(root, t0, t1):
    """Calibrated Bx, By [pT] of all files overlapping [t0, t1] on one time axis (s since t0).
    Returns (t, bx, by, files); gaps between files stay visible as a time jump."""
    days = np.arange(t0.astype('datetime64[D]') - np.timedelta64(1, 'D'),
                     t1.astype('datetime64[D]') + np.timedelta64(1, 'D'))
    cand = []
    for d in days:
        ds = str(d).replace('-', '')
        dd = os.path.join(root, ds)
        if os.path.isdir(dd):
            for sec, path in list_files(dd):
                cand.append((d.astype('datetime64[ms]') + np.timedelta64(int(sec * 1000), 'ms'), path))
    cand.sort()
    parts, used = [], []
    for fstart, path in cand:
        f0s = (fstart - t0) / np.timedelta64(1, 's')
        if f0s > (t1 - t0) / np.timedelta64(1, 's') or f0s + FILE_LEN_SEC + 2 < 0:
            continue
        data = read_file(path)
        if data is None:
            continue
        bx, by = data
        if SEG_REMOVE_DC in ('file', 'segment'):                # remove the ADC mid-scale offset
            bx, by = bx - bx.mean(), by - by.mean()
        parts.append([f0s + np.arange(bx.size) / FS, bx, by])
        used.append(os.path.basename(path))
    if not parts:
        return None
    for i in range(len(parts) - 1):                  # a file may overrun the next one by a few ms
        keep = parts[i][0] < parts[i + 1][0][0]
        parts[i] = [p[keep] for p in parts[i]]
    t = np.concatenate([p[0] for p in parts])
    return t, np.concatenate([p[1] for p in parts]), np.concatenate([p[2] for p in parts]), used


def minmax_decimate(t, y, nmax):
    nb = max(nmax // 2, 1)
    k = int(np.ceil(y.size / nb))
    n = (y.size // k) * k
    yy = y[:n].reshape(-1, k)
    return t[:n].reshape(-1, k).mean(axis=1), yy.min(axis=1), yy.max(axis=1)


def plot_segment(seg, t, bx, by, desc, used, outpath):
    t0 = parse_time(seg['start'])
    title = seg.get('title', '')
    rows = [('Bx (N–S)', bx, 'navy'), ('By (E–W)', by, 'darkred')]
    if SEG_SHOW_TOTAL:
        rows.append(('|B horizontal|', np.hypot(bx, by), 'darkgreen'))
    nr = len(rows)
    fig = plt.figure(figsize=SEG_FIGSIZE)
    gs = GridSpec(nr, 2 if SEG_HODOGRAPH else 1, width_ratios=[3, 1] if SEG_HODOGRAPH else [1],
                  hspace=0.12, wspace=0.18, figure=fig)
    axes = []
    for i, (name, y, col) in enumerate(rows):
        ax = fig.add_subplot(gs[i, 0], sharex=axes[0] if axes else None)
        if y.size > SEG_MAX_POINTS:
            tc, mn, mx = minmax_decimate(t, y, SEG_MAX_POINTS)
            ax.fill_between(tc, mn, mx, color=col, alpha=0.5, lw=0)
            ax.plot(tc, mn, color=col, lw=0.4)
            ax.plot(tc, mx, color=col, lw=0.4)
        else:
            ax.plot(t, y, color=col, lw=0.8)
        ax.set_ylabel(f'{name}\n(pT)')
        ax.grid(True, alpha=0.3)
        ax.text(0.01, 0.95, f'rms {np.sqrt(np.mean(y ** 2)):.3g} pT   p-p {np.ptp(y):.3g} pT',
                transform=ax.transAxes, fontsize=8, va='top', bbox=dict(fc='w', ec='none', alpha=0.85))
        if i < nr - 1:
            ax.tick_params(labelbottom=False)
        axes.append(ax)
    axes[-1].set_xlabel('Time since segment start (s)')
    axes[0].set_xlim(t[0], t[-1])

    if SEG_HODOGRAPH:
        axh = fig.add_subplot(gs[:, 1])
        step = max(1, t.size // 20000)
        sc = axh.scatter(by[::step], bx[::step], c=t[::step], s=3, cmap='viridis')
        lim = 1.05 * max(np.abs(bx).max(), np.abs(by).max(), 1e-9)
        axh.set_xlim(-lim, lim); axh.set_ylim(-lim, lim); axh.set_aspect('equal')
        axh.axhline(0, color='k', lw=0.5); axh.axvline(0, color='k', lw=0.5)
        axh.set_xlabel('By  (E–W, → east)  (pT)'); axh.set_ylabel('Bx  (N–S, ↑ north)  (pT)')
        axh.set_title('hodograph (cw here = cw from above)', fontsize=8)
        fig.colorbar(sc, ax=axh, shrink=0.6, label='time (s)')

    when = str(t0.astype('datetime64[ms]')).replace('T', ' ')
    fig.suptitle(f'{title}   {when} UTC,  {seg["dur"]:g} s   |   {desc}   |   fs = {FS:.2f} Hz   |   '
                 f'files: {", ".join(used)}', fontsize=9)
    fig.savefig(outpath, dpi=SEG_DPI, bbox_inches='tight')
    plt.close(fig)


def run(root, out_dir, segments=None):
    """Plot every segment of `segments` (default: SEGMENTS of the config). Returns the written files."""
    os.makedirs(out_dir, exist_ok=True)
    written = []
    for seg in (SEGMENTS if segments is None else segments):
        t0 = parse_time(seg['start'])
        dur = float(seg['dur'])
        t1 = t0 + np.timedelta64(int(dur * 1000), 'ms')
        win = load_window(root, t0, t1)
        if win is None:
            print(f'  ! no data files for {seg["start"]} (+{dur:g} s) in {root}')
            continue
        t, bx, by, used = win
        sos, desc = segment_filter(seg.get('filter'))
        if sos is not None:
            bx, by = signal.sosfiltfilt(sos, bx), signal.sosfiltfilt(sos, by)
        m = (t >= 0) & (t <= dur)
        if m.sum() < 2:
            print(f'  ! segment {seg["start"]} (+{dur:g} s) is outside the data (gap?)')
            continue
        t, bx, by = t[m], bx[m], by[m]
        if SEG_REMOVE_DC == 'segment':
            bx, by = bx - bx.mean(), by - by.mean()
        name = str(t0).replace('-', '').replace(':', '').replace('T', '_')[:15] + f'_{dur:g}s'
        if seg.get('title'):
            name += '_' + ''.join(ch if ch.isalnum() else '-' for ch in seg['title'])[:30]
        outpath = os.path.join(out_dir, name + '.png')
        plot_segment(seg, t, bx, by, desc, used, outpath)
        written.append(outpath)
        print(f'  saved {os.path.basename(outpath)}  ({t.size} samples, files: {", ".join(used)})')
    return written
