#!/usr/bin/env python3
"""
run_pulses.py -- search the days in DATA_ROOT for periodic rectangular pulses and summarise them.

    python run_pulses.py                 # all days, settings from cfg_pulses.py
    python run_pulses.py 20261116        # only the given day(s)

Output in <OUTPUT_DIR>/<PULSE_DIR>/:  YYYYMMDD_pulses.png, pulses_YYYYMMDD.csv (every pulse),
                                      summary.csv and summary_days.png (all days)
"""
import os
import sys
import importlib

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
C = importlib.import_module('cfg_pulses')

import elf_core as core
import elf_pulses as pulses
core.apply_config(C)
pulses.apply_config(C)


def main():
    root = C.DATA_ROOT if os.path.isabs(C.DATA_ROOT) else os.path.join(SCRIPT_DIR, C.DATA_ROOT)
    base = C.OUTPUT_DIR if os.path.isabs(C.OUTPUT_DIR) else os.path.join(SCRIPT_DIR, C.OUTPUT_DIR)
    out = os.path.join(base, C.PULSE_DIR)
    os.makedirs(out, exist_ok=True)
    days = core.list_days(root)
    if sys.argv[1:]:
        days = [d for d in days if d in sys.argv[1:]]
    if not days:
        print(f'No YYYYMMDD directories found in {root}')
        return
    results = []
    for day in days:
        print(f'{day}:')
        res = pulses.process_day(day, os.path.join(root, day))
        pulses.plot_day(res, os.path.join(out, f'{day}_pulses.png'))
        pulses.write_csv(res, out)
        f, l = res['first'], res['last']
        print(f'  {res["n_pulses"]} pulses ({res["n_candidates"]} candidate pairs, {res["n_edges"]} edges)' +
              (f'; first {pulses.fmt_t(f[0])}, last {pulses.fmt_t(l[0])}' if f else ''))
        results.append(res)
    if results:
        pulses.write_summary_csv(results, os.path.join(out, 'summary.csv'))
        pulses.plot_summary(results, os.path.join(out, 'summary_days.png'))
        print(f'saved to {out}')


if __name__ == '__main__':
    main()
