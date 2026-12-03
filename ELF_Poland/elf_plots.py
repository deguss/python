#!/usr/bin/env python3
"""
elf_plots.py -- all figures of the daily ELF analysis (spectra, time series, polarization,
band heading / amplitude and peak-frequency trace plots).

All settings come from a config module: call apply_config(cfg) once before plotting.
"""
import os
from datetime import datetime

import numpy as np
import matplotlib
matplotlib.use('Agg')                      # no GUI needed, just save PNGs
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

from elf_core import (CHANNELS, ROWS, ROW_TITLES, COMP_NAMES, filter_description, band_polarization,
                      axial_linear_corr,
                      mask_text, day_label, comps_of, pooled_mean)


def apply_config(cfg):
    """Make all UPPER_CASE settings of the config module available as globals of this module."""
    globals().update({k: v for k, v in vars(cfg).items() if k.isupper()})


def plot_spectra(day, f_sel, acc, sp, outpath):
    t_centers = (np.arange(acc['Bx']['n'].size) + 0.5) * SPEC_AVG_SEC / 3600.0

    # common colour range for all dynamic spectra
    if SPEC_CLIM is not None:
        vmin, vmax = SPEC_CLIM
    else:
        vals = np.concatenate([sp['asd'][k].compressed() for k in ROWS])
        vals = vals[vals > 0]
        vmin, vmax = np.percentile(vals, SPEC_CLIM_PCT) if vals.size else (1e-3, 1.0)

    # common x-range for all day-spectrum panels
    if ASD_XLIM is not None:
        xlim = ASD_XLIM
    else:
        v = np.concatenate([sp['day'][k][np.isfinite(sp['day'][k]) & (sp['day'][k] > 0)]
                            for k in ROWS])
        xlim = (v.min() / 1.5, v.max() * 1.5) if v.size else (1e-2, 1e2)

    fig = plt.figure(figsize=SPEC_FIGSIZE)
    nrow = len(ROWS)
    gs = GridSpec(nrow, 2, width_ratios=list(SPEC_WIDTH_RATIOS), wspace=0.16, hspace=0.25,
                  figure=fig)
    axm_first = None

    for row, key in enumerate(ROWS):
        ax = fig.add_subplot(gs[row, 0])
        pm = ax.pcolormesh(t_centers, f_sel, sp['asd'][key].T, shading='auto',
                           cmap=SPEC_CMAP, norm=LogNorm(vmin=vmin, vmax=vmax),
                           rasterized=True)
        ax.set_xlim(0, 24)
        ax.set_xticks(range(0, 25, 2))
        ax.set_ylim(FMIN, FMAX)
        if SPEC_FREQ_LOG:
            ax.set_yscale('log')
        ax.set_ylabel('Frequency (Hz)')
        ax.set_title(ROW_TITLES[key], loc='left', fontsize=11)
        if row == nrow - 1:
            ax.set_xlabel('Time (UTC hours)')
        else:
            ax.tick_params(labelbottom=False)
        cb = fig.colorbar(pm, ax=ax, pad=0.01, fraction=0.04)
        cb.set_label('ASD (pT/√Hz)')

        axm = fig.add_subplot(gs[row, 1], sharey=ax, sharex=axm_first)
        if axm_first is None:
            axm_first = axm
        axm.plot(sp['day'][key], f_sel, color='k', lw=0.8, zorder=2)
        axm.set_xscale('log')
        axm.set_xlim(xlim)
        # heavy grid on the decades (1, 10, 100, ...), light grid on the minor ticks
        axm.grid(True, which='major', axis='x', color='k', lw=1.3, alpha=0.75, zorder=0)
        axm.grid(True, which='minor', axis='x', color='gray', lw=0.4, alpha=0.4, zorder=0)
        axm.grid(True, which='major', axis='y', color='gray', lw=0.5, alpha=0.4, zorder=0)
        axm.tick_params(labelleft=False)
        axm.set_title(f'day {ASD_STAT}', fontsize=9)
        if row == nrow - 1:
            axm.set_xlabel('ASD (pT/√Hz)')

        # peak markers
        for k, (fp, ap) in enumerate(sp['peaks'][key]):
            col = PEAK_COLORS[k % len(PEAK_COLORS)]
            axm.plot(ap, fp, marker='o', ms=7, ls='none', color=col, mec='k', zorder=5,
                     label=f'{fp:.2f} Hz')
            if PEAK_LABEL in ('text', 'both'):
                axm.annotate(f'{fp:.2f} Hz', (ap, fp), xytext=(7, 0),
                             textcoords='offset points', va='center', fontsize=8,
                             color='k', zorder=6)
            if PEAK_MARK_SPEC:
                ax.plot(0.004, fp, marker='>', ms=8, color=col, mec='k', ls='none',
                        transform=ax.get_yaxis_transform(), clip_on=False, zorder=6)
        if sp['peaks'][key] and PEAK_LABEL in ('legend', 'both'):
            axm.legend(loc='upper right', fontsize=8, framealpha=0.9, title='peaks',
                       title_fontsize=8, handletextpad=0.3, borderpad=0.4)

    fig.suptitle(f'{day[:4]}-{day[4:6]}-{day[6:]}   NFFT={NFFT} (df={FS / NFFT:.3f} Hz), '
                 f'overlap={OVERLAP:g}, {WINDOW}, {SPEC_AVG_SEC:g} s bins, {filter_description()}',
                 fontsize=10)
    fig.savefig(outpath, dpi=SPEC_DPI, bbox_inches='tight')
    plt.close(fig)


def plot_timeseries(day, acc, outpath):
    fig, axes = plt.subplots(2, 1, figsize=TS_FIGSIZE, sharex=True)
    colors = {'Bx': 'navy', 'By': 'darkred'}
    for ax, ch in zip(axes, CHANNELS):
        a = acc[ch]
        if a['tc']:
            tc = np.concatenate(a['tc'])
            mn = np.concatenate(a['mn'])
            mx = np.concatenate(a['mx'])
            ax.fill_between(tc, mn, mx, color=colors[ch], alpha=0.35, linewidth=0)
            ax.plot(tc, mn, color=colors[ch], lw=0.4)
            ax.plot(tc, mx, color=colors[ch], lw=0.4)
        ax.set_ylabel(f'{ch} (pT)')
        ax.grid(True, alpha=0.3)
    axes[-1].set_xlim(0, 24)
    axes[-1].set_xticks(range(0, 25, 2))
    axes[-1].set_xlabel('Time (UTC hours)')
    axes[0].set_title(f'{day[:4]}-{day[4:6]}-{day[6:]}  filtered time series, {filter_description()} '
                      f'(min/max envelope, ≤{TS_MAX_POINTS} points/channel)')
    fig.tight_layout()
    fig.savefig(outpath, dpi=TS_DPI)
    plt.close(fig)

def plot_timeseries_1m(day, acc, out_dir):
    """Save one 60-second Bx/By time-series PNG per chunk into out_dir."""
    chunks = acc.get('ts1m', [])
    if not chunks:
        return 0
    os.makedirs(out_dir, exist_ok=True)
    fdesc = filter_description()
    n_saved = 0

    for t_start, bx, by in chunks:
        hh = int(t_start // 3600)
        mm = int((t_start % 3600) // 60)
        ss = int(round(t_start % 60))
        stamp = f'{hh:02d}{mm:02d}{ss:02d}'
        outpath = os.path.join(out_dir, f'{day}_{stamp}_1m.png')

        n = min(bx.size, by.size)
        bx, by = bx[:n], by[:n]
        step = max(int(np.ceil(n / max(TS_1M_MAX_POINTS // 2, 1))), 1)

        fig, axes = plt.subplots(2, 1, figsize=TS_1M_FIGSIZE, sharex=True)
        for ax, sig, ch, col in zip(axes, (bx, by), ('Bx (N–S)', 'By (E–W)'), ('navy', 'darkred')):
            if step == 1:
                t = np.arange(n) / FS
                ax.plot(t, sig, color=col, lw=0.6)
            else:
                nb = n // step
                seg = sig[:nb * step].reshape(nb, step)
                tc = (np.arange(nb) + 0.5) * step / FS
                mn, mx = seg.min(axis=1), seg.max(axis=1)
                ax.fill_between(tc, mn, mx, color=col, alpha=0.35, linewidth=0)
                ax.plot(tc, mn, color=col, lw=0.4)
                ax.plot(tc, mx, color=col, lw=0.4)
            rms = float(np.std(sig))
            pp = float(np.ptp(sig))
            ax.text(0.01, 0.92, f'rms {rms:.3g} pT   p-p {pp:.3g} pT',
                    transform=ax.transAxes, fontsize=8, va='top',
                    bbox=dict(fc='w', ec='none', alpha=0.8))
            ax.set_ylabel(f'{ch}\n(pT)')
            ax.grid(True, alpha=0.3)

        axes[-1].set_xlim(0, TS_1M_SEC)
        axes[-1].set_xlabel('Time since minute start (s)')
        axes[0].set_title(
            f'{day[:4]}-{day[4:6]}-{day[6:]} {hh:02d}:{mm:02d}:{ss:02d} UTC  '
            f'({TS_1M_SEC:g} s, {fdesc}, fs={FS:.2f} Hz)',
            fontsize=10,
        )
        fig.tight_layout()
        fig.savefig(outpath, dpi=TS_1M_DPI)
        plt.close(fig)
        n_saved += 1

    return n_saved    


def plot_polarization(day, f_sel, acc, freqs, outpath):
    """Per line / mode (one column each): bearing vs time (colour = degree of polarization),
    band amplitude vs time, [ellipticity vs time], [bearing vs amplitude scatter], rose diagram."""
    res = [(f0, band_polarization(f_sel, acc, f0)) for f0 in freqs]
    res = [(f0, r) for f0, r in res if r is not None]
    if not res:
        return False
    nc = len(res)

    rows = ['bearing', 'amp']
    if POL_SHOW_ELLIPTICITY:
        rows.append('ellip')
    if POL_SHOW_SCATTER:
        rows.append('scatter')
    rows.append('rose')
    ratio = dict(bearing=2.0, amp=1.4, ellip=1.4, scatter=2.3, rose=2.6)
    heights = [ratio[k] for k in rows]
    ri = {k: i for i, k in enumerate(rows)}
    time_rows = [k for k in rows if k in ('bearing', 'amp', 'ellip')]
    last_time = time_rows[-1]

    fig = plt.figure(figsize=(POL_FIGSIZE[0], POL_FIGSIZE[1] * sum(heights) / 6.0))
    gs = GridSpec(len(rows), nc + 1, height_ratios=heights, width_ratios=[1.0] * nc + [0.04],
                  hspace=0.78, wspace=0.3, figure=fig)
    sc_dop, sc_ut = None, None

    for c, (f0, r) in enumerate(res):
        col = PEAK_COLORS[c % len(PEAK_COLORS)]
        sel = r['ok'] & (r['dop'] >= POL_MIN_DOP) & np.isfinite(r['bearing'])
        n_sel = int(sel.sum())

        # axial mean of the bearing (180 deg ambiguity -> doubled angle)
        if n_sel:
            b = r['bearing'][sel]
            w = r['power'][sel] if POL_WEIGHT == 'power' else np.ones(n_sel)
            z = np.sum(w * np.exp(2j * np.radians(b)))
            mean_b = (np.degrees(np.angle(z)) / 2.0) % 180.0
            R = np.abs(z) / np.sum(w)
        else:
            mean_b, R = np.nan, np.nan

        # --- bearing vs time, colour = degree of polarization ---
        ax1 = fig.add_subplot(gs[ri['bearing'], c])
        if n_sel:
            sc_dop = ax1.scatter(r['t'][sel], r['bearing'][sel], c=r['dop'][sel], s=18,
                                 cmap='plasma', vmin=0, vmax=1, edgecolors='none')
        else:
            ax1.text(0.5, 0.5, 'no estimate above DOP threshold', transform=ax1.transAxes,
                     ha='center', va='center', fontsize=9)
        ax1.set_ylim(0, 180)
        ax1.set_yticks([0, 45, 90, 135, 180])
        ax1.set_yticklabels(['0 (N–S)', '45', '90 (E–W)', '135', '180 (N–S)'])
        ax1.set_title(f'{f0:.2f} Hz  (±{POL_BAND_HZ / 2:g} Hz band)', color=col,
                      fontsize=11, fontweight='bold')
        if c == 0:
            ax1.set_ylabel('Source bearing (° from N, mod 180)')
        first_ax = ax1
        axes_t = {'bearing': ax1}

        # --- band amplitude vs time ---
        ax2 = fig.add_subplot(gs[ri['amp'], c], sharex=ax1)
        if r['ok'].any():
            ax2.semilogy(r['t'][r['ok']], r['amp'][r['ok']], '.-', color=col, lw=0.8, ms=4)
        ax2.grid(True, which='both', alpha=0.3)
        if c == 0:
            ax2.set_ylabel('Band ASD, total H (pT/√Hz)')
        axes_t['amp'] = ax2

        # --- ellipticity vs time (Stokes V) ---
        if POL_SHOW_ELLIPTICITY:
            ax3 = fig.add_subplot(gs[ri['ellip'], c], sharex=ax1)
            se = sel & np.isfinite(r['ellip'])
            if se.any():
                ax3.scatter(r['t'][se], r['ellip'][se], c=r['dop'][se], s=18, cmap='plasma',
                            vmin=0, vmax=1, edgecolors='none')
                ax3.text(0.02, 0.06, f'median {np.median(r["ellip"][se]):+.2f}',
                         transform=ax3.transAxes, fontsize=8,
                         bbox=dict(fc='w', ec='none', alpha=0.8))
            ax3.axhline(0, color='k', lw=0.8)
            ax3.set_ylim(-1.05, 1.05)
            ax3.set_yticks([-1, -0.5, 0, 0.5, 1])
            if c == 0:
                ax3.set_ylabel('Ellipticity\n(−1 ccw … +1 cw)')
            axes_t['ellip'] = ax3

        for k in time_rows:
            ax = axes_t[k]
            ax.set_xlim(0, 24)
            ax.set_xticks(range(0, 25, 4))
            ax.grid(True, alpha=0.3)
            if k == last_time:
                ax.set_xlabel('Time (UTC hours)')
            else:
                ax.tick_params(labelbottom=False)

        # --- bearing vs amplitude: two-source test ---
        if POL_SHOW_SCATTER:
            ax4 = fig.add_subplot(gs[ri['scatter'], c])
            sa = sel & np.isfinite(r['amp']) & (r['amp'] > 0)
            if sa.sum() >= 5:
                amp, brg = r['amp'][sa], r['bearing'][sa]
                if POL_SCATTER_CENTERED:
                    y = ((brg - mean_b + 90.0) % 180.0) - 90.0            # -90 ... +90 around the mean axis
                else:
                    y = brg
                sc_ut = ax4.scatter(amp, y, c=r['t'][sa], s=22, cmap='twilight_shifted', vmin=0,
                                    vmax=24, edgecolors='k', linewidths=0.3, zorder=3)
                # trend: axial mean bearing in logarithmic amplitude bins
                edges = np.percentile(np.log10(amp), np.linspace(0, 100, POL_SCATTER_BINS + 1))
                xs, ys = [], []
                for lo, hi in zip(edges[:-1], edges[1:]):
                    m = (np.log10(amp) >= lo) & (np.log10(amp) <= hi)
                    if m.sum() >= 5:
                        zz = np.mean(np.exp(2j * np.radians(brg[m])))
                        tb = (np.degrees(np.angle(zz)) / 2.0) % 180.0
                        if POL_SCATTER_CENTERED:
                            tb = ((tb - mean_b + 90.0) % 180.0) - 90.0
                        if ys and abs(tb - ys[-1]) > 90:
                            xs.append(np.nan)
                            ys.append(np.nan)
                        xs.append(10 ** np.median(np.log10(amp)[m]))
                        ys.append(tb)
                ax4.plot(xs, ys, 'o-', color='w', lw=5, zorder=4)
                ax4.plot(xs, ys, 'o-', color='k', lw=2, ms=5, zorder=5)
                rcl = axial_linear_corr(np.log10(amp), brg)
                ax4.text(0.02, 0.95, f'N = {int(sa.sum())},  circ-lin. r = {rcl:.2f}',
                         transform=ax4.transAxes, fontsize=8, va='top',
                         bbox=dict(fc='w', ec='none', alpha=0.85), zorder=6)
            ax4.set_xscale('log')
            if POL_SCATTER_CENTERED:
                ax4.set_ylim(-90, 90)
                ax4.set_yticks([-90, -45, 0, 45, 90])
                if c == 0:
                    ax4.set_ylabel('Bearing − mean axis (°)')
                ax4.set_title(f'mean axis {mean_b:.0f}°', fontsize=9)
            else:
                ax4.set_ylim(0, 180)
                ax4.set_yticks([0, 45, 90, 135, 180])
                if c == 0:
                    ax4.set_ylabel('Source bearing (° from N, mod 180)')
            ax4.set_xlabel('Band ASD, total H (pT/√Hz)')
            ax4.grid(True, which='both', alpha=0.3)

        # --- rose diagram (180° ambiguity -> symmetric) ---
        ax5 = fig.add_subplot(gs[ri['rose'], c], projection='polar')
        if n_sel:
            th = np.concatenate([b, b + 180.0]) % 360.0
            ww = np.concatenate([w, w])
            hist, edges = np.histogram(np.radians(th), bins=POL_ROSE_BINS,
                                       range=(0, 2 * np.pi), weights=ww)
            ctr = 0.5 * (edges[1:] + edges[:-1])
            ax5.bar(ctr, hist, width=2 * np.pi / POL_ROSE_BINS, color=col, alpha=0.8,
                    edgecolor='k', lw=0.4)
            ax5.set_title(f'N = {n_sel}   axis {mean_b:.0f}° / {(mean_b + 180) % 360:.0f}°   '
                          f'R = {R:.2f}', fontsize=9, pad=14)
        else:
            ax5.set_title('no data', fontsize=9, pad=14)
        ax5.set_theta_zero_location('N')
        ax5.set_theta_direction(-1)
        ax5.set_thetagrids(range(0, 360, 45), labels=['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'])
        ax5.tick_params(axis='y', labelsize=7)

    # colour bars in their own column, so the panels stay aligned
    top_rows = slice(0, ri[last_time] + 1)
    if sc_dop is not None:
        cax = fig.add_subplot(gs[top_rows, nc])
        fig.colorbar(sc_dop, cax=cax).set_label('degree of polarization')
    if sc_ut is not None:
        cax = fig.add_subplot(gs[ri['scatter'], nc])
        fig.colorbar(sc_ut, cax=cax, ticks=[0, 6, 12, 18, 24]).set_label('UTC hour')
    weight = 'power-weighted' if POL_WEIGHT == 'power' else 'unweighted'
    fig.suptitle(f'{day[:4]}-{day[4:6]}-{day[6:]}   polarization, {POL_AVG_SEC:g} s estimates, '
                 f'DOP ≥ {POL_MIN_DOP:g}, {weight} rose, By positive {POL_BY_POSITIVE}, '
                 f'offset {POL_AZIMUTH_OFFSET_DEG:+g}°, {filter_description()}', fontsize=10)
    fig.savefig(outpath, dpi=POL_DPI, bbox_inches='tight')
    plt.close(fig)
    return True


def day_colors(n):
    if n <= 10:
        return [plt.cm.tab10(i) for i in range(n)]
    return [plt.cm.turbo(i / max(n - 1, 1)) for i in range(n)]


def plot_sr_heading(results, out_dir):
    """One figure per Schumann mode: bearing and band ASD (total horizontal, or the first
    component if 'H' is not analysed), all days overlaid, bold mean over the recording."""
    nd = len(results)
    cols = day_colors(nd)
    days = [str(r['day']) for r in results]
    comps = comps_of(results[0])
    ci = comps.index('H') if 'H' in comps else 0
    paths = []
    for m, fnom in enumerate(SR_MODES_HZ):
        tc, mb, ma, axis, R = pooled_mean(results, m, ci)
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=SR_HEADING_FIGSIZE, sharex=True,
                                       gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.08))
        for r, c in zip(results, cols):
            good = r['ok'][m] & (r['dop'][m] >= SR_MIN_DOP) & np.isfinite(r['bearing'][m])
            ax1.scatter(r['hd_t'][good], r['bearing'][m][good], s=7, color=c, alpha=0.55,
                        edgecolors='none')
            g2 = r['ok'][m] & np.isfinite(r['amp'][ci][m])
            ax2.semilogy(r['hd_t'][g2], r['amp'][ci][m][g2], '-', color=c, lw=0.7, alpha=0.6)

        # bold mean curves (bearing line is broken where it wraps around 0/180 deg)
        xs, ys = [], []
        for i in range(len(tc)):
            if i and np.isfinite(mb[i]) and np.isfinite(mb[i - 1]) and abs(mb[i] - mb[i - 1]) > 90:
                xs.append(np.nan)
                ys.append(np.nan)
            xs.append(tc[i])
            ys.append(mb[i])
        ax1.plot(xs, ys, '-', color='w', lw=5.5, zorder=5)
        h1, = ax1.plot(xs, ys, 'o-', color='k', lw=2.5, ms=5, zorder=6,
                       label=f'MEAN of {nd} days: axis {axis:.0f}°, R = {R:.2f}')
        ax2.plot(tc, ma, '-', color='w', lw=5.5, zorder=5)
        h2, = ax2.plot(tc, ma, 'o-', color='k', lw=2.5, ms=5, zorder=6,
                       label=f'MEAN of {nd} days ({SR_MEAN_STAT}, {SR_MEAN_BIN_SEC / 60:g} min bins)')
        ax2.set_yscale('log')

        ax1.set_ylim(0, 180)
        ax1.set_yticks([0, 45, 90, 135, 180])
        ax1.set_yticklabels(['0 (N–S)', '45', '90 (E–W)', '135', '180 (N–S)'])
        ax1.set_ylabel('Source bearing (° from N, mod 180)')
        ax1.grid(True, alpha=0.3)
        ax1.legend(handles=[h1], loc='lower left', fontsize=10, framealpha=0.95)
        ax2.set_ylabel(f'Band ASD, {COMP_NAMES[comps[ci]]} (pT/√Hz)')
        ax2.set_xlabel('Time (UTC hours)')
        ax2.set_xlim(0, 24)
        ax2.set_xticks(range(0, 25, 2))
        ax2.grid(True, which='both', alpha=0.3)
        ax2.legend(handles=[h2], loc='upper right', fontsize=10, framealpha=0.95)
        ax1.set_title(f'{SR_NAME} {SR_MODE_WORD} {m + 1} (nominal {fnom:g} Hz, band ±{SR_BAND_HZ / 2:g} Hz)   '
                      f'{nd} days: {day_label(days[0])} – {day_label(days[-1])}\n'
                      f'bearing from estimates with DOP ≥ {SR_MIN_DOP:g}, {SR_AVG_SEC:g} s averages; '
                      f'masked lines: {mask_text()}; {filter_description()}', fontsize=10)
        handles = [Line2D([0], [0], color=c, lw=2, label=day_label(d)) for c, d in zip(cols, days)]
        fig.legend(handles=handles, loc='center right', fontsize=9, title='days',
                   bbox_to_anchor=(0.995, 0.5))
        fig.subplots_adjust(left=0.07, right=0.87, top=0.91, bottom=0.07)
        p = os.path.join(out_dir, f'{SR_NAME.lower()}_{SR_MODE_WORD}{m + 1}_{fnom:g}Hz_heading.png')
        fig.savefig(p, dpi=SR_DPI)
        plt.close(fig)
        paths.append(os.path.basename(p))
    return paths


def plot_sr_amplitude(results, out_dir):
    """Daily course of the band ASD of each Schumann mode, separately for Bx, By (and total H):
    (a) one figure per mode: components in rows, all days overlaid, bold mean;
    (b) an overview with the mean curves of the three modes, components in columns."""
    nd = len(results)
    cols = day_colors(nd)
    days = [str(r['day']) for r in results]
    comps = comps_of(results[0])
    nc = len(comps)
    paths = []

    for m, fnom in enumerate(SR_MODES_HZ):
        fig, axes = plt.subplots(nc, 1, figsize=SR_AMP_FIGSIZE, sharex=True,
                                 sharey=SR_AMP_SHARE_Y, squeeze=False,
                                 gridspec_kw=dict(hspace=0.1))
        axes = axes[:, 0]
        for ci, (c, ax) in enumerate(zip(comps, axes)):
            tc, _, ma, _, _ = pooled_mean(results, m, ci)
            for r, col in zip(results, cols):
                g = r['ok'][m] & np.isfinite(r['amp'][ci][m])
                ax.semilogy(r['hd_t'][g], r['amp'][ci][m][g], '-', color=col, lw=0.7, alpha=0.6)
            ax.plot(tc, ma, '-', color='w', lw=5.5, zorder=5)
            h, = ax.plot(tc, ma, 'o-', color='k', lw=2.5, ms=5, zorder=6,
                         label=f'MEAN of {nd} days ({SR_MEAN_STAT}, {SR_MEAN_BIN_SEC / 60:g} min bins)')
            ax.set_yscale('log')
            ax.set_ylabel(f'{COMP_NAMES[c]}\nband ASD (pT/√Hz)')
            ax.grid(True, which='both', alpha=0.3)
            ax.legend(handles=[h], loc='upper right', fontsize=9, framealpha=0.95)
        axes[-1].set_xlabel('Time (UTC hours)')
        axes[-1].set_xlim(0, 24)
        axes[-1].set_xticks(range(0, 25, 2))
        axes[0].set_title(f'{SR_NAME} {SR_MODE_WORD} {m + 1} (nominal {fnom:g} Hz, band ±{SR_BAND_HZ / 2:g} Hz) '
                          f'— amplitude, {nd} days: {day_label(days[0])} – {day_label(days[-1])}\n'
                          f'{SR_AVG_SEC:g} s averages; masked lines: {mask_text()}; '
                          f'{filter_description()}', fontsize=10)
        handles = [Line2D([0], [0], color=c, lw=2, label=day_label(d)) for c, d in zip(cols, days)]
        fig.legend(handles=handles, loc='center right', fontsize=9, title='days',
                   bbox_to_anchor=(0.995, 0.5))
        fig.subplots_adjust(left=0.08, right=0.87, top=0.93, bottom=0.07)
        p = os.path.join(out_dir, f'{SR_NAME.lower()}_{SR_MODE_WORD}{m + 1}_{fnom:g}Hz_amplitude.png')
        fig.savefig(p, dpi=SR_DPI)
        plt.close(fig)
        paths.append(os.path.basename(p))

    # ---- overview: mean daily course of the three modes, one panel per component ----
    fig, axes = plt.subplots(1, nc, figsize=(SR_TRACE_FIGSIZE[0], 5.5), sharey=True, squeeze=False)
    axes = axes[0]
    for ci, (c, ax) in enumerate(zip(comps, axes)):
        for m, fnom in enumerate(SR_MODES_HZ):
            tc, _, ma, _, _ = pooled_mean(results, m, ci)
            ax.semilogy(tc, ma, 'o-', ms=3, lw=1.8, color=PEAK_COLORS[m % len(PEAK_COLORS)],
                        label=f'{SR_MODE_WORD} {m + 1} ({fnom:g} Hz)')
        ax.set_title(COMP_NAMES[c], fontsize=11)
        ax.set_xlim(0, 24)
        ax.set_xticks(range(0, 25, 4))
        ax.set_xlabel('Time (UTC hours)')
        ax.grid(True, which='both', alpha=0.3)
        if ci == 0:
            ax.set_ylabel('Band ASD, mean of days (pT/√Hz)')
            ax.legend(loc='best', fontsize=9)
    fig.suptitle(f'Mean daily course of the {SR_NAME} band amplitudes: {nd} days '
                 f'({day_label(days[0])} – {day_label(days[-1])}); masked lines: {mask_text()}',
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    p = os.path.join(out_dir, 'amplitude_overview.png')
    fig.savefig(p, dpi=SR_DPI)
    plt.close(fig)
    paths.append(os.path.basename(p))
    return paths


def _trace_grid(nc, nm, **kw):
    fig, axes = plt.subplots(nc, nm, figsize=(SR_TRACE_FIGSIZE[0], 0.75 * SR_TRACE_FIGSIZE[1] * nc),
                             squeeze=False, **kw)
    return fig, axes


def plot_sr_trace_day(r, outpath):
    """Peak frequency vs time of day for one day: rows = components, columns = modes.
    Panels of one column share the y axis, so Bx and By can be compared directly."""
    comps = comps_of(r)
    nc, nm = len(comps), len(SR_MODES_HZ)
    fig, axes = _trace_grid(nc, nm, sharex=True, sharey='col')
    for ci, c in enumerate(comps):
        for m in range(nm):
            ax = axes[ci, m]
            col = PEAK_COLORS[m % len(PEAK_COLORS)]
            fm = r['f0'][ci][m]
            good = np.isfinite(fm)
            err = np.where(np.isfinite(r['f0err'][ci][m]), r['f0err'][ci][m], 0.0)
            if good.any():
                ax.errorbar(r['tr_t'][good], fm[good], yerr=err[good], fmt='o-', ms=4, lw=0.8,
                            capsize=2, color=col)
            df0 = r['day_f0'][ci][m]
            if np.isfinite(df0):
                e = r['day_err'][ci][m]
                ax.axhline(df0, color='k', ls='--', lw=1,
                           label=f'day fit {df0:.2f}' + (f' ± {e:.2f} Hz' if np.isfinite(e) else ' Hz'))
                ax.legend(loc='best', fontsize=9)
            if ci == 0:
                ax.set_title(f'{SR_MODE_WORD} {m + 1} (nominal {SR_MODES_HZ[m]:g} Hz)', color=col,
                             fontweight='bold')
            ax.set_xlim(0, 24)
            ax.set_xticks(range(0, 25, 4))
            ax.grid(True, alpha=0.3)
            if ci == nc - 1:
                ax.set_xlabel('Time (UTC hours)')
            if m == 0:
                ax.set_ylabel(f'{COMP_NAMES[c]}\npeak frequency (Hz)')
    fig.suptitle(f'{day_label(r["day"])}   {SR_NAME} peak frequency, {SR_TRACK_SEC / 3600:g} h estimates '
                 f'({SR_TRACK_STAT} PSD, {SR_PEAK_METHOD} fit); masked lines: {mask_text()}',
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(outpath, dpi=SR_DPI)
    plt.close(fig)


def plot_sr_trace_period(results, out_dir):
    """(1) all days overlaid vs time of day, (2) entire registration on a date axis.
    Rows = components, columns = modes."""
    comps = comps_of(results[0])
    nc, nm = len(comps), len(SR_MODES_HZ)
    nd = len(results)
    cols = day_colors(nd)
    days = [str(r['day']) for r in results]

    # ---- (1) overlay ----
    fig, axes = _trace_grid(nc, nm, sharex=True, sharey='col')
    for ci, c in enumerate(comps):
        for m in range(nm):
            ax = axes[ci, m]
            for r, col, d in zip(results, cols, days):
                fm = r['f0'][ci][m]
                good = np.isfinite(fm)
                ax.plot(r['tr_t'][good], fm[good], 'o-', ms=3.5, lw=0.9, color=col,
                        label=day_label(d))
            if ci == 0:
                ax.set_title(f'{SR_MODE_WORD} {m + 1} (nominal {SR_MODES_HZ[m]:g} Hz) — {nd} days overlaid',
                             fontsize=11)
            ax.set_xlim(0, 24)
            ax.set_xticks(range(0, 25, 4))
            ax.grid(True, alpha=0.3)
            if ci == nc - 1:
                ax.set_xlabel('Time (UTC hours)')
            if m == 0:
                ax.set_ylabel(f'{COMP_NAMES[c]}\npeak frequency (Hz)')
    axes[0, -1].legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=9, title='days')
    fig.suptitle(f'{SR_NAME} peak frequency vs time of day, {SR_TRACK_SEC / 3600:g} h estimates '
                 f'({SR_TRACK_STAT} PSD, {SR_PEAK_METHOD} fit); masked lines: {mask_text()}',
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    p1 = os.path.join(out_dir, 'period_overlay.png')
    fig.savefig(p1, dpi=SR_DPI, bbox_inches='tight')
    plt.close(fig)

    # ---- (2) entire registration ----
    fig, axes = _trace_grid(nc, nm, sharex=True, sharey='col')
    bases = [datetime.strptime(d, '%Y%m%d') for d in days]
    for ci, c in enumerate(comps):
        for m in range(nm):
            ax = axes[ci, m]
            col = PEAK_COLORS[m % len(PEAK_COLORS)]
            tx, fy = [], []
            for i, (r, b0) in enumerate(zip(results, bases)):
                if i and (b0 - bases[i - 1]).days > 1:        # missing day(s): break the line
                    tx.append(np.nan)
                    fy.append(np.nan)
                tx.extend(mdates.date2num(b0) + r['tr_t'] / 24.0)
                fy.extend(r['f0'][ci][m])
            ax.plot(tx, fy, 'o-', ms=3, lw=0.7, color=col,
                    label=f'{SR_TRACK_SEC / 3600:g} h estimates')
            dd = np.array([r['day_f0'][ci][m] for r in results])
            de = np.array([r['day_err'][ci][m] for r in results])
            gd = np.isfinite(dd)
            if gd.any():
                xd = np.array([mdates.date2num(b0) + 0.5 for b0 in bases])
                ax.errorbar(xd[gd], dd[gd], yerr=np.where(np.isfinite(de[gd]), de[gd], 0), fmt='D',
                            color='k', ms=6, capsize=3, zorder=5,
                            label=f'daily fit: mean {np.mean(dd[gd]):.2f} Hz, σ {np.std(dd[gd]):.2f} Hz')
            ax.xaxis.set_major_locator(mdates.AutoDateLocator())
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
            if ci == 0:
                ax.set_title(f'{SR_MODE_WORD} {m + 1} (nominal {SR_MODES_HZ[m]:g} Hz) — {nd} days', fontsize=11)
            ax.grid(True, alpha=0.3)
            ax.legend(loc='best', fontsize=8)
            if m == 0:
                ax.set_ylabel(f'{COMP_NAMES[c]}\npeak frequency (Hz)')
    fig.suptitle(f'{SR_NAME} peak frequency over the entire registration: {nd} days '
                 f'({day_label(days[0])} – {day_label(days[-1])}); masked lines: {mask_text()}',
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    p2 = os.path.join(out_dir, 'period_trace.png')
    fig.savefig(p2, dpi=SR_DPI)
    plt.close(fig)
    return [os.path.basename(p1), os.path.basename(p2)]
