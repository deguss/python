#!/usr/bin/env python3
"""
elf_core.py -- numerical core of the daily ELF analysis (no plotting).

Reading + calibration, pre-filter, segment FFTs (PSD and Bx-By cross-spectrum accumulated in
time bins), day spectra and peak markers, polarization (bearing / degree of polarization) and the
per-component band amplitude + peak-frequency tracking of the line/resonance set in SR_MODES_HZ.

All settings come from a config module (cfg_schumann.py, cfg_mains.py, ...): call
apply_config(cfg) once before using any function.
"""
import os
import re
import sys
import io
import contextlib
import warnings

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import signal
from scipy.signal import find_peaks
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from ELA11C_ADCread import ela11c_adc_read
from Calibrate_HYL import calibrate_hyl

DAY_SEC = 86400.0
FILE_RE = re.compile(r'^(\d{8})(\d{2})(\d{2})\.dat$', re.IGNORECASE)
DAY_RE = re.compile(r'^\d{8}$')
CHANNELS = ('Bx', 'By')
ROWS = ('Bx', 'By', 'H')                       # rows of the spectra figure
ROW_TITLES = {'Bx': 'Bx (N–S)', 'By': 'By (E–W)',
              'H': 'Total horizontal  √(Sxx + Syy)'}
COMP_NAMES = {'Bx': 'Bx (N–S)', 'By': 'By (E–W)', 'H': 'total horizontal'}


def apply_config(cfg):
    """Make all UPPER_CASE settings of the config module available as globals of this module."""
    globals().update({k: v for k, v in vars(cfg).items() if k.isupper()})


def design_filter():
    """Cascade of second-order sections: optional high-pass + low-pass + notches."""
    sections = []
    if HP_ENABLE:
        sections.append(signal.butter(HP_ORDER, HP_CUTOFF_HZ, btype='highpass',
                                      fs=FS, output='sos'))
    if LP_ENABLE:
        sections.append(signal.butter(LP_ORDER, LP_CUTOFF_HZ, btype='lowpass',
                                      fs=FS, output='sos'))
    if NOTCH_ENABLE:
        for k in range(1, NOTCH_N_HARMONICS + 1):
            f0 = NOTCH_FREQ_HZ * k
            if f0 >= FS / 2:
                break
            q = f0 / NOTCH_BW_HZ                      # constant bandwidth for all notches
            b, a = signal.iirnotch(f0, q, fs=FS)
            sections.append(signal.tf2sos(b, a))
    return np.vstack(sections) if sections else None


def filter_description():
    parts = []
    if HP_ENABLE:
        parts.append(f'HP {HP_CUTOFF_HZ:g} Hz (n={HP_ORDER})')
    if LP_ENABLE:
        parts.append(f'LP {LP_CUTOFF_HZ:g} Hz (n={LP_ORDER})')
    if NOTCH_ENABLE:
        parts.append(f'notch {NOTCH_FREQ_HZ:g} Hz x{NOTCH_N_HARMONICS} (BW {NOTCH_BW_HZ:g} Hz)')
    return ', '.join(parts) if parts else 'no filter'


def apply_filter(sos, x, zi):
    if sos is None:
        return x, None
    if zi is None:
        zi = signal.sosfilt_zi(sos) * x[0]
    y, zf = signal.sosfilt(sos, x, zi=zi)
    return y, zf


def list_days(root):
    days = sorted(d for d in os.listdir(root)
                  if DAY_RE.match(d) and os.path.isdir(os.path.join(root, d)))
    if DAYS is not None:
        days = [d for d in days if d in set(DAYS)]
    return days


def list_files(day_dir):
    """Return [(start_second_of_day, path), ...] sorted by time."""
    out = []
    for name in os.listdir(day_dir):
        m = FILE_RE.match(name)
        if m:
            sec = int(m.group(2)) * 3600 + int(m.group(3)) * 60
            out.append((sec, os.path.join(day_dir, name)))
    return sorted(out)


def read_file(path):
    """Read + calibrate one file -> (Bx, By) in pT as float64 arrays, or None."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):     # silence the reader's print
            bx, by, nr, _ = ela11c_adc_read(path)
            bx, by = calibrate_hyl(bx, by)
    except Exception as exc:
        print(f'    ! cannot read {os.path.basename(path)}: {exc}')
        return None
    if nr < MIN_FILE_SEC * FS:
        print(f'    ! {os.path.basename(path)} too short ({nr} samples), skipped')
        return None
    return np.asarray(bx, dtype=np.float64), np.asarray(by, dtype=np.float64)


def process_day(day, day_dir):
    files = list_files(day_dir)
    if not files:
        print(f'  no data files in {day_dir}')
        return None

    sos = design_filter()
    nperseg = int(NFFT)
    hop = max(nperseg - int(round(NFFT * OVERLAP)), 1)
    win = signal.get_window(WINDOW, nperseg)
    f_all = np.fft.rfftfreq(nperseg, 1.0 / FS)
    fmask = (f_all >= FMIN) & (f_all <= FMAX)
    f_sel = f_all[fmask]
    n_tbins = int(np.ceil(DAY_SEC / SPEC_AVG_SEC))

    # PSD scaling (density, one-sided) -- same normalisation as scipy.signal.spectrogram
    onesided = np.full(f_all.size, 2.0)
    onesided[0] = 1.0
    if nperseg % 2 == 0:
        onesided[-1] = 1.0
    fac = (onesided / (FS * np.sum(win ** 2)))[fmask]

    # |H(f)|^2 of the pre-filter (used to compensate its slope in the Schumann analysis)
    if sos is not None:
        _, h = signal.sosfreqz(sos, worN=f_sel, fs=FS)
        resp2 = np.abs(h) ** 2
    else:
        resp2 = np.ones(f_sel.size)

    def seg_fft(x):
        """Detrended + windowed segment FFTs (only the selected bins) and segment times."""
        v = sliding_window_view(x, nperseg)[::hop]
        if DETREND in ('constant', 'linear'):
            v = signal.detrend(v, type=DETREND, axis=1)
        Z = np.fft.rfft(v * win, axis=1)[:, fmask]
        t = (np.arange(v.shape[0]) * hop + nperseg / 2) / FS
        return Z, t

    # time series bin size (min/max envelope)
    ts_bin_sec = DAY_SEC / max(TS_MAX_POINTS // 2, 1)
    ts_nb = max(int(round(ts_bin_sec * FS)), 1)

    acc = {ch: dict(S=np.zeros((n_tbins, f_sel.size)), n=np.zeros(n_tbins),
                    zi=None, offset=None, tc=[], mn=[], mx=[]) for ch in CHANNELS}
    acc['Sxy'] = np.zeros((n_tbins, f_sel.size), dtype=complex)    # cross-spectrum sum
    acc['resp2'] = resp2
    prev_t0 = None
    n_ok = 0

    for t0, path in files:
        data = read_file(path)
        if data is None:
            prev_t0 = None
            continue
        contiguous = prev_t0 is not None and abs((t0 - prev_t0) - FILE_LEN_SEC) < 2.0
        prev_t0 = t0
        n_ok += 1

        xs = {}
        for ch, x in zip(CHANNELS, data):
            a = acc[ch]
            if REMOVE_DC:
                if a['offset'] is None:
                    a['offset'] = float(np.mean(x))
                x = x - a['offset']
            if not contiguous:
                a['zi'] = None                     # reset filter state after a gap
                if a['tc']:                        # break the line in the time series plot
                    a['tc'].append(np.array([np.nan]))
                    a['mn'].append(np.array([np.nan]))
                    a['mx'].append(np.array([np.nan]))
            x, a['zi'] = apply_filter(sos, x, a['zi'])
            xs[ch] = x

            # ---- min/max envelope for the time series ----
            nbins = x.size // ts_nb
            if nbins > 0:
                seg = x[:nbins * ts_nb].reshape(nbins, ts_nb)
                a['mn'].append(seg.min(axis=1))
                a['mx'].append(seg.max(axis=1))
                a['tc'].append((t0 + (np.arange(nbins) + 0.5) * ts_nb / FS) / 3600.0)

        # ---- segment FFTs of both channels -> PSDs and cross-spectrum, binned in time ----
        nmin = min(xs['Bx'].size, xs['By'].size)
        if nmin >= nperseg:
            Zx, tseg = seg_fft(xs['Bx'][:nmin])
            Zy, _ = seg_fft(xs['By'][:nmin])
            idx = np.clip(((t0 + tseg) // SPEC_AVG_SEC).astype(int), 0, n_tbins - 1)
            np.add.at(acc['Bx']['S'], idx, fac * np.abs(Zx) ** 2)
            np.add.at(acc['By']['S'], idx, fac * np.abs(Zy) ** 2)
            np.add.at(acc['Sxy'], idx, fac * np.conj(Zx) * Zy)
            np.add.at(acc['Bx']['n'], idx, 1.0)
            np.add.at(acc['By']['n'], idx, 1.0)

    if n_ok == 0:
        return None
    print(f'  {n_ok}/{len(files)} files processed')
    return f_sel, acc


def find_asd_peaks(f, asd):
    """Top PEAK_N peaks of a spectrum within [PEAK_FMIN, PEAK_FMAX].
    Returns [(f_peak, amplitude), ...] sorted by frequency. The peak frequency is
    refined by parabolic interpolation of the log-spectrum (sub-bin accuracy)."""
    if not PEAK_ENABLE or f.size < 5 or not np.any(np.isfinite(asd)):
        return []
    a = np.nan_to_num(np.asarray(asd, dtype=float), nan=0.0)
    df = f[1] - f[0]
    if PEAK_TARGETS_HZ:                       # fixed target frequencies (e.g. mains harmonics)
        out = []
        for ft in PEAK_TARGETS_HZ:
            ii = np.where(np.abs(f - ft) <= PEAK_TARGET_TOL_HZ)[0]
            if ii.size < 3:
                continue
            i = int(ii[np.argmax(a[ii])])
            if i < 1 or i > f.size - 2:
                continue
            la, lb, lc = np.log(np.maximum(a[[i - 1, i, i + 1]], 1e-30))
            denom = la - 2 * lb + lc
            off = float(np.clip(0.5 * (la - lc) / denom, -0.5, 0.5)) if denom < 0 else 0.0
            out.append((f[i] + off * df, float(np.exp(lb - 0.25 * (la - lc) * off))))
        return out
    idx = np.where((f >= PEAK_FMIN) & (f <= PEAK_FMAX))[0]
    if idx.size < 3:
        return []
    sub = a[idx]
    kw = dict(distance=max(int(round(PEAK_MIN_SEP_HZ / df)), 1), prominence=0)
    if PEAK_MIN_WIDTH_HZ > 0:
        kw['width'] = PEAK_MIN_WIDTH_HZ / df
    pk, props = find_peaks(sub, **kw)
    if pk.size == 0:
        return []
    key = props['prominences'] if PEAK_RANK == 'prominence' else sub[pk]
    pk = np.sort(pk[np.argsort(key)[::-1][:PEAK_N]])
    out = []
    for j in pk:
        i = idx[j]
        la, lb, lc = np.log(np.maximum(a[[i - 1, i, i + 1]], 1e-30))
        denom = la - 2 * lb + lc
        off = float(np.clip(0.5 * (la - lc) / denom, -0.5, 0.5)) if denom < 0 else 0.0
        out.append((f[i] + off * df, float(np.exp(lb - 0.25 * (la - lc) * off))))
    return out


def compute_spectra(f_sel, acc):
    """ASD(t, f), day spectrum and peaks for Bx, By and total horizontal 'H'."""
    S = {'Bx': acc['Bx']['S'], 'By': acc['By']['S']}
    S['H'] = S['Bx'] + S['By']
    n = acc['Bx']['n']
    sp = dict(asd={}, day={}, peaks={})
    for key in ROWS:
        with np.errstate(invalid='ignore', divide='ignore'), warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            raw = np.sqrt(S[key] / n[:, None])                # [pT/sqrt(Hz)], NaN where no data
            if ASD_STAT == 'median':
                day = np.nanmedian(raw, axis=0)
            elif n.sum() > 0:
                day = np.sqrt(S[key].sum(axis=0) / n.sum())
            else:
                day = np.full(f_sel.size, np.nan)
        sp['asd'][key] = np.ma.masked_invalid(raw)
        sp['day'][key] = day
        sp['peaks'][key] = find_asd_peaks(f_sel, day)
    return sp


def group_sum(v, k):
    """Sum consecutive groups of k rows (zero-padded at the end)."""
    ng = int(np.ceil(v.shape[0] / k))
    pad = ng * k - v.shape[0]
    if pad:
        v = np.concatenate([v, np.zeros((pad,) + v.shape[1:], dtype=v.dtype)])
    return v.reshape((ng, k) + v.shape[1:]).sum(axis=1)


def band_series(acc, bmask, avg_sec, resp2=None):
    """Bearing [deg, 0..180), degree of polarization, band ASD [pT/sqrt(Hz), total horizontal]
    in the frequency bins `bmask`, one estimate per avg_sec. If resp2 (|H|^2 of the pre-filter)
    is given, the band ASD is corrected for it."""
    if not bmask.any():
        return None
    sxx = acc['Bx']['S'][:, bmask]
    syy = acc['By']['S'][:, bmask]
    sxy = acc['Sxy'][:, bmask]
    w = 1.0 if resp2 is None else 1.0 / np.maximum(resp2[bmask], 1e-6)
    ic = ((sxx + syy) * w).sum(axis=1)                 # (filter-corrected) total power per 1-min bin
    sxx, syy, sxy = sxx.sum(axis=1), syy.sum(axis=1), sxy.sum(axis=1)
    if POL_BY_POSITIVE == 'west':
        sxy = -sxy
    k = max(int(round(avg_sec / SPEC_AVG_SEC)), 1)
    sxx, syy, sxy, ic, cnt = (group_sum(v, k) for v in (sxx, syy, sxy, ic, acc['Bx']['n']))
    I = sxx + syy
    ok = (cnt > 0) & (I > 0)
    with np.errstate(invalid='ignore', divide='ignore'):
        Q = sxx - syy                      # Stokes-like parameters of the 2x2 coherency matrix
        U = 2 * sxy.real
        V = -2 * sxy.imag                  # >0: B vector rotates clockwise seen from above (N -> E)
        dop = np.sqrt(Q ** 2 + U ** 2 + V ** 2) / I
        ellip = V / np.sqrt(Q ** 2 + U ** 2 + V ** 2)   # sin(2*chi): 0 linear, +-1 circular
        psi = 0.5 * np.arctan2(U, Q)       # B-field axis, from north towards east
        bearing = (np.degrees(psi) + 90.0 + POL_AZIMUTH_OFFSET_DEG) % 180.0
        amp = np.sqrt(ic / cnt / bmask.sum())
        power = I / cnt
    return dict(t=(np.arange(I.size) + 0.5) * k * SPEC_AVG_SEC / 3600.0, bearing=bearing,
                dop=dop, amp=amp, ok=ok, power=power, ellip=ellip)


def axial_linear_corr(x, bearing_deg):
    """Circular-linear correlation (0 ... 1, Mardia) between a linear variable x and an axial
    direction (bearing mod 180 deg, treated with the doubled angle). NaN if undefined."""
    x = np.asarray(x, dtype=float)
    a = 2.0 * np.radians(np.asarray(bearing_deg, dtype=float))
    ok = np.isfinite(x) & np.isfinite(a)
    if ok.sum() < 5 or np.std(x[ok]) == 0:
        return np.nan
    x, c, sn = x[ok], np.cos(a[ok]), np.sin(a[ok])
    if np.std(c) == 0 or np.std(sn) == 0:
        return np.nan
    rxc, rxs, rcs = np.corrcoef(x, c)[0, 1], np.corrcoef(x, sn)[0, 1], np.corrcoef(c, sn)[0, 1]
    den = 1.0 - rcs ** 2
    if den < 1e-9:
        return np.nan
    return float(np.sqrt(max((rxc ** 2 + rxs ** 2 - 2 * rxc * rxs * rcs) / den, 0.0)))


def band_polarization(f_sel, acc, f0):
    """Polarization estimates in the band f0 +- POL_BAND_HZ/2, one per POL_AVG_SEC."""
    return band_series(acc, np.abs(f_sel - f0) <= POL_BAND_HZ / 2, POL_AVG_SEC)


def mask_lines():
    """SR_LINE_MASK as a tuple of (centre, half-width) pairs (a single pair is accepted too)."""
    lines = SR_LINE_MASK
    if len(lines) == 2 and np.isscalar(lines[0]):
        lines = (lines,)
    return tuple(lines)


def line_mask(f):
    """True for frequency bins belonging to the man-made lines in SR_LINE_MASK."""
    m = np.zeros(f.size, dtype=bool)
    for fl, hw in mask_lines():
        m |= np.abs(f - fl) <= hw
    return m


def mask_text():
    lines = mask_lines()
    return ', '.join(f'{c:g}±{h:g} Hz' for c, h in lines) if lines else 'none'


def comp_S(acc, c):
    """Summed PSD (time bins x frequency) of component c: 'Bx', 'By' or 'H' (= Bx + By)."""
    if c == 'H':
        return acc['Bx']['S'] + acc['By']['S']
    return acc[c]['S']


def fit_peak(f, p, lo, hi, bad):
    """Peak frequency of a broad resonance in the window [lo, hi] of the PSD p(f).
    Bins flagged in `bad` (masked lines) are left out. Returns (f_peak, error) in Hz,
    NaN if no sensible peak was found."""
    sel = (f >= lo) & (f <= hi) & ~bad & np.isfinite(p) & (p > 0)
    if sel.sum() < 8:
        return np.nan, np.nan
    x, y = f[sel], p[sel]
    y = y / y.max()
    nsm = max(int(SR_SMOOTH_BINS), 1)
    ys = np.convolve(y, np.ones(nsm) / nsm, mode='same') if nsm > 1 else y.copy()
    ys[0], ys[-1] = y[0], y[-1]
    i0 = int(np.argmax(ys[1:-1])) + 1

    if SR_PEAK_METHOD == 'max':                          # parabolic interpolation of the maximum
        la, lb, lc = np.log(np.maximum(ys[i0 - 1:i0 + 2], 1e-30))
        den = la - 2 * lb + lc
        off = float(np.clip(0.5 * (la - lc) / den, -0.5, 0.5)) if den < 0 else 0.0
        return float(x[i0] + off * np.median(np.diff(x))), np.nan

    fc = 0.5 * (lo + hi)

    def model(ff, a, f0, g, b, c):                       # Lorentzian + linear background
        return a / (1.0 + ((ff - f0) / g) ** 2) + b + c * (ff - fc)

    p0 = [max(ys[i0] - ys.min(), 0.05), float(np.clip(x[i0], lo + 1e-3, hi - 1e-3)), 1.0,
          float(ys.min()), 0.0]
    try:
        popt, pcov = curve_fit(model, x, y, p0=p0, sigma=np.maximum(y, 0.05),
                               bounds=([0.0, lo, 0.3, -1.0, -5.0], [10.0, hi, 4.0, 5.0, 5.0]),
                               max_nfev=2000)
    except (RuntimeError, ValueError):
        return np.nan, np.nan
    f0 = float(popt[1])
    if f0 <= lo + 0.02 or f0 >= hi - 0.02:               # stuck at the window edge -> no peak
        return np.nan, np.nan
    err = float(np.sqrt(pcov[1, 1])) if np.isfinite(pcov[1, 1]) else np.nan
    return f0, err


def sr_stat(rows):
    """Median (or mean) of the finite 1-min PSDs, None if there are too few."""
    rows = rows[np.all(np.isfinite(rows), axis=1)]
    if rows.shape[0] < SR_TRACK_MIN_BINS:
        return None
    return np.median(rows, axis=0) if SR_TRACK_STAT == 'median' else np.mean(rows, axis=0)


def sr_compute_day(day, f_sel, acc):
    """Per day and per component (SR_COMPONENTS): band ASD per SR_AVG_SEC and peak frequency per
    SR_TRACK_SEC of the first Schumann modes; bearing/DOP from both components together.
    Returns a dict of arrays (saved as .npz)."""
    resp2 = acc['resp2'] if SR_CORRECT_FILTER else None
    bad = line_mask(f_sel)
    comps = list(SR_COMPONENTS)
    nc, nm = len(comps), len(SR_MODES_HZ)
    n = acc['Bx']['n']

    # ---- bearing (both components) and band ASD (each component) ----
    k = max(int(round(SR_AVG_SEC / SPEC_AVG_SEC)), 1)
    cnt = group_sum(n, k)
    nt = cnt.size
    bearing, dop = (np.full((nm, nt), np.nan) for _ in range(2))
    amp = np.full((nc, nm, nt), np.nan)
    ok = np.zeros((nm, nt), dtype=bool)
    for m, f0 in enumerate(SR_MODES_HZ):
        bmask = (np.abs(f_sel - f0) <= SR_BAND_HZ / 2) & ~bad
        s = band_series(acc, bmask, SR_AVG_SEC, resp2)
        if s is None:
            continue
        bearing[m], dop[m], ok[m] = s['bearing'], s['dop'], s['ok']
        w = 1.0 if resp2 is None else 1.0 / np.maximum(resp2[bmask], 1e-6)
        for ci, c in enumerate(comps):
            ic = group_sum((comp_S(acc, c)[:, bmask] * w).sum(axis=1), k)
            with np.errstate(invalid='ignore', divide='ignore'):
                amp[ci, m] = np.sqrt(ic / cnt / bmask.sum())

    # ---- peak frequency tracking, separately for each component ----
    kt = max(int(round(SR_TRACK_SEC / SPEC_AVG_SEC)), 1)
    nb = int(np.ceil(n.size / kt))
    f0 = np.full((nc, nm, nb), np.nan)
    f0e = np.full((nc, nm, nb), np.nan)
    day_f0 = np.full((nc, nm), np.nan)
    day_err = np.full((nc, nm), np.nan)
    for ci, c in enumerate(comps):
        S = comp_S(acc, c)
        if SR_CORRECT_FILTER:
            S = S / np.maximum(acc['resp2'], 1e-6)[None, :]
        with np.errstate(invalid='ignore', divide='ignore'):
            P = S / n[:, None]                            # mean PSD of each 1-min bin (NaN if empty)
        for b in range(nb):
            p = sr_stat(P[b * kt:(b + 1) * kt])
            if p is None:
                continue
            for m, (lo, hi) in enumerate(SR_SEARCH_HZ):
                f0[ci, m, b], f0e[ci, m, b] = fit_peak(f_sel, p, lo, hi, bad)
        pday = sr_stat(P)
        if pday is not None:
            for m, (lo, hi) in enumerate(SR_SEARCH_HZ):
                day_f0[ci, m], day_err[ci, m] = fit_peak(f_sel, pday, lo, hi, bad)

    return dict(day=np.array(day), modes=np.array(SR_MODES_HZ), comps=np.array(comps),
                hd_t=(np.arange(nt) + 0.5) * k * SPEC_AVG_SEC / 3600.0,
                bearing=bearing, dop=dop, amp=amp, ok=ok,
                tr_t=(np.arange(nb) + 0.5) * kt * SPEC_AVG_SEC / 3600.0,
                f0=f0, f0err=f0e, day_f0=day_f0, day_err=day_err)


def day_label(d):
    d = str(d)
    return f'{d[:4]}-{d[4:6]}-{d[6:]}'


def comps_of(r):
    return [str(x) for x in r['comps']]


def pooled_mean(results, m, ci):
    """Mean over all days in bins of SR_MEAN_BIN_SEC: axial-mean bearing (mode m) and the
    band ASD of component index ci."""
    step = SR_MEAN_BIN_SEC / 3600.0
    edges = np.arange(0.0, 24.0 + 1e-9, step)
    nb = len(edges) - 1
    t = np.concatenate([r['hd_t'] for r in results])
    b = np.concatenate([r['bearing'][m] for r in results])
    a = np.concatenate([r['amp'][ci][m] for r in results])
    ok = np.concatenate([r['ok'][m] for r in results])
    dop = np.concatenate([r['dop'][m] for r in results])
    okb = ok & (dop >= SR_MIN_DOP) & np.isfinite(b)
    oka = ok & np.isfinite(a)
    idx = np.clip(np.digitize(t, edges) - 1, 0, nb - 1)
    tc = 0.5 * (edges[:-1] + edges[1:])
    mb = np.full(nb, np.nan)
    ma = np.full(nb, np.nan)
    for j in range(nb):
        sa = (idx == j) & oka
        if sa.sum() >= 2:
            ma[j] = np.median(a[sa]) if SR_MEAN_STAT == 'median' else np.mean(a[sa])
        sb = (idx == j) & okb
        if sb.sum() >= 3:
            z = np.mean(np.exp(2j * np.radians(b[sb])))
            mb[j] = (np.degrees(np.angle(z)) / 2.0) % 180.0
    if okb.any():
        z = np.mean(np.exp(2j * np.radians(b[okb])))
        axis, R = (np.degrees(np.angle(z)) / 2.0) % 180.0, float(np.abs(z))
    else:
        axis, R = np.nan, np.nan
    return tc, mb, ma, axis, R


def load_sr(path):
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}
