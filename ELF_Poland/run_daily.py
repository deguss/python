#!/usr/bin/env python3
"""
run_daily.py -- daily ELF analysis runner (reads every YYYYMMDD folder, writes the PNGs).

    python run_daily.py              # Schumann resonances        (settings: cfg_schumann.py)
    python run_daily.py mains        # 50 Hz mains + harmonics    (settings: cfg_mains.py)

Files:  run_daily.py  (this runner)  +  elf_core.py (numerics)  +  elf_plots.py (figures)
        +  cfg_<name>.py (settings)  +  ELA11C_ADCread.py, Calibrate_HYL.py (readers)
Output (per config, in OUTPUT_DIR):
        spectra/  timeseries/  polarization/                       (every day)
        <name>_heading/ <name>_amplitude/ <name>_trace/            (band analysis of SR_MODES_HZ)
"""
import os
import sys
import importlib

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

CFG_NAME = sys.argv[1] if len(sys.argv) > 1 else 'schumann'
CFG_NAME = 'schumann'
C = importlib.import_module(f'cfg_{CFG_NAME}')

import elf_core as core
import elf_plots as plots
core.apply_config(C)
plots.apply_config(C)


def main():
    root = C.DATA_ROOT if os.path.isabs(C.DATA_ROOT) else os.path.join(SCRIPT_DIR, C.DATA_ROOT)
    out_dir = C.OUTPUT_DIR if os.path.isabs(C.OUTPUT_DIR) else os.path.join(SCRIPT_DIR, C.OUTPUT_DIR)
    d_spec = os.path.join(out_dir, C.SUBDIR_SPECTRA)
    d_ts = os.path.join(out_dir, C.SUBDIR_TIMESERIES)
    d_pol = os.path.join(out_dir, C.SUBDIR_POLARIZATION)
    d_srh = os.path.join(out_dir, C.SUBDIR_SR_HEADING)
    d_sra = os.path.join(out_dir, C.SUBDIR_SR_AMPLITUDE)
    d_srt = os.path.join(out_dir, C.SUBDIR_SR_TRACE)
    d_src = os.path.join(out_dir, C.SUBDIR_SR_CACHE)
    dirs = [d_spec, d_ts] + ([d_pol] if C.POL_ENABLE else []) + \
           ([d_srh, d_sra, d_srt, d_src] if C.SR_ENABLE else [])
    for d in dirs:
        os.makedirs(d, exist_ok=True)

    days = core.list_days(root)
    if not days:
        print(f'No YYYYMMDD directories found in {root}')
        return
    print(f'config: {CFG_NAME}   data: {root}   output: {out_dir}')

    for day in days:
        spec_png = os.path.join(d_spec, f'{day}_spectra.png')
        ts_png = os.path.join(d_ts, f'{day}_timeseries.png')
        d_ts1m = os.path.join(out_dir, getattr(C, 'SUBDIR_TS_1M', 'timeseries_1m'))
        if getattr(C, 'TS_1M_ENABLE', False):
            os.makedirs(d_ts1m, exist_ok=True)        
        pol_png = os.path.join(d_pol, f'{day}_polarization.png')
        sr_png = os.path.join(d_srt, f'{day}_trace.png')
        sr_cache = os.path.join(d_src, f'{day}.npz')
        needed = [spec_png, ts_png] + ([pol_png] if C.POL_ENABLE else []) + \
                 ([sr_png, sr_cache] if C.SR_ENABLE else [])
        if C.SKIP_EXISTING and all(os.path.exists(p) for p in needed):
            print(f'{day}: already done, skipped')
            continue
        print(f'{day}:')
        res = core.process_day(day, os.path.join(root, day))
        if res is None:
            continue
        f_sel, acc = res
        sp = core.compute_spectra(f_sel, acc)
        plots.plot_spectra(day, f_sel, acc, sp, spec_png)
        plots.plot_timeseries(day, acc, ts_png)
        saved = [os.path.join(C.SUBDIR_SPECTRA, os.path.basename(spec_png)),
                 os.path.join(C.SUBDIR_TIMESERIES, os.path.basename(ts_png))]
        if getattr(C, 'TS_1M_ENABLE', False):
            n_1m = plots.plot_timeseries_1m(day, acc, d_ts1m)
            saved.append(f'{getattr(C, "SUBDIR_TS_1M", "timeseries_1m")}/ ({n_1m} plots)')
        if C.POL_ENABLE:
            freqs = C.POL_FREQS if C.POL_FREQS else [fp for fp, _ in sp['peaks']['H']]
            if plots.plot_polarization(day, f_sel, acc, freqs, pol_png):
                saved.append(os.path.join(C.SUBDIR_POLARIZATION, os.path.basename(pol_png)))
            else:
                print('  polarization skipped (no peaks / frequencies to analyse)')
        if C.SR_ENABLE:
            r = core.sr_compute_day(day, f_sel, acc)
            np.savez(sr_cache, **r)
            plots.plot_sr_trace_day(r, sr_png)
            saved.append(os.path.join(C.SUBDIR_SR_TRACE, os.path.basename(sr_png)))
        print('  saved ' + ', '.join(saved))

    # ---- multi-day band plots (from the per-day cache) ----
    if C.SR_ENABLE:
        results = [core.load_sr(os.path.join(d_src, f'{d}.npz')) for d in days
                   if os.path.exists(os.path.join(d_src, f'{d}.npz'))]
        n_all = len(results)
        want = [str(c) for c in C.SR_COMPONENTS]
        keep = [r for r in results if 'comps' in r and core.comps_of(r) == want]
        if keep:
            ref = keep[0]
            keep = [r for r in keep
                    if r['hd_t'].shape == ref['hd_t'].shape and r['tr_t'].shape == ref['tr_t'].shape
                    and np.allclose(r['modes'], ref['modes'])]
        if len(keep) < n_all:
            print(f'  ! {n_all - len(keep)} cached day(s) from older/different SR settings ignored '
                  f'(rerun them with SKIP_EXISTING = False)')
        results = keep
        if results:
            print(f'{C.SR_NAME} multi-day plots from {len(results)} day(s):')
            h = plots.plot_sr_heading(results, d_srh)
            a = plots.plot_sr_amplitude(results, d_sra)
            t = plots.plot_sr_trace_period(results, d_srt)
            print('  saved ' + ', '.join([os.path.join(C.SUBDIR_SR_HEADING, x) for x in h] +
                                         [os.path.join(C.SUBDIR_SR_AMPLITUDE, x) for x in a] +
                                         [os.path.join(C.SUBDIR_SR_TRACE, x) for x in t]))


if __name__ == '__main__':
    main()
