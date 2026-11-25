#!/usr/bin/env python3
"""
run_segments.py -- plot the time signal of chosen segments.

    python run_segments.py                              # segments listed in SEGMENTS (cfg_schumann.py)
    python run_segments.py mains                        # same, with the settings of cfg_mains.py
    python run_segments.py schumann 2026-11-10T14:21:00 0.2             # one ad-hoc segment, raw
    python run_segments.py schumann 2026-11-10T14:20:30 60 lp=25        # with a filter: hp=, lp=, bp=lo-hi, notch=f0:bw
    python run_segments.py schumann 2026-11-10T14:21:00 0.2 bp=45-55
"""
import os
import sys
import importlib

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

args = sys.argv[1:]
CFG_NAME = args.pop(0) if args and not args[0][:2].isdigit() else 'schumann'
C = importlib.import_module(f'cfg_{CFG_NAME}')

import elf_core as core
import elf_segments as seg
core.apply_config(C)
seg.apply_config(C)


def adhoc_segment(a):
    s = dict(start=a[0], dur=float(a[1]), title='adhoc')
    f = {}
    for tok in a[2:]:
        k, v = tok.split('=')
        if k in ('hp', 'lp'):
            f[k] = float(v)
        elif k == 'bp':
            f[k] = tuple(float(x) for x in v.split('-'))
        elif k == 'notch':
            f[k] = tuple(float(x) for x in v.split(':'))
        elif k == 'order':
            f[k] = int(v)
    s['filter'] = f or None
    return s


def main():
    root = C.DATA_ROOT if os.path.isabs(C.DATA_ROOT) else os.path.join(SCRIPT_DIR, C.DATA_ROOT)
    base = C.OUTPUT_DIR if os.path.isabs(C.OUTPUT_DIR) else os.path.join(SCRIPT_DIR, C.OUTPUT_DIR)
    out_dir = os.path.join(base, C.SEG_DIR)
    segments = [adhoc_segment(args)] if len(args) >= 2 else None
    seg.run(root, out_dir, segments)


if __name__ == '__main__':
    main()
