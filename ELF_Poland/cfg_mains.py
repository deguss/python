"""
cfg_mains.py -- 50 Hz mains and its harmonics, analysed with the same machinery as the Schumann
resonances:  "harmonic 1 / 2 / 3"  =  50 / 150 / 250 Hz.

    python run_daily.py mains

Everything that is not set here is taken from cfg_schumann.py (DATA_ROOT, FS, NFFT, ...).
"""
from cfg_schumann import *

# ---- separate output folder, so the Schumann results are not overwritten --------------------
OUTPUT_DIR = DATA_ROOT.rstrip('/\\') + '_mains'
SUBDIR_SR_HEADING   = 'mains_heading'
SUBDIR_SR_AMPLITUDE = 'mains_amplitude'
SUBDIR_SR_TRACE     = 'mains_trace'
SUBDIR_SR_CACHE     = 'mains_cache'

# ---- pre-processing: the line IS the signal -> no low-pass / notch / high-pass ---------------
HP_ENABLE    = False
LP_ENABLE    = False            # (or LP_ENABLE = True, LP_CUTOFF_HZ = 400.0 to limit the bandwidth)
NOTCH_ENABLE = False

# ---- frequency range of the spectra: must contain 50 ... 250 Hz -----------------------------
FMIN = 40.0
FMAX = 260.0

# ---- marker lines on the day spectra: fixed targets instead of an automatic peak search -----
PEAK_ENABLE        = True
PEAK_TARGETS_HZ    = (50.0, 150.0, 250.0)
PEAK_TARGET_TOL_HZ = 1.5        # the harmonics drift k times as much as the fundamental

# ---- polarization figure (field axis / bearing, degree of polarization, rose) ---------------
POL_ENABLE  = True
POL_FREQS   = (50.0, 150.0, 250.0)
POL_BAND_HZ = 2.0               # +-1 Hz: covers the drift of the 5th harmonic (+-0.5 Hz)
POL_MIN_DOP = 0.2

# ---- band analysis: amplitude, bearing and peak-frequency tracking of 50 / 150 / 250 Hz -----
SR_ENABLE         = True
SR_NAME           = 'Mains'
SR_MODE_WORD      = 'harmonic'
SR_MODES_HZ       = (50.0, 150.0, 250.0)
SR_SEARCH_HZ      = ((48.0, 52.0), (148.0, 152.0), (248.0, 252.0))    # search window per line
SR_BAND_HZ        = 2.0         # band for amplitude and bearing around each line [Hz]
SR_LINE_MASK      = ()          # nothing to cut out
SR_CORRECT_FILTER = True        # (no pre-filter -> correction is 1)
SR_AVG_SEC        = 300.0       # one amplitude / bearing estimate every 5 min
SR_MEAN_BIN_SEC   = 1800.0
SR_TRACK_SEC      = 300.0       # one frequency estimate every 5 min (mains frequency varies fast)
SR_TRACK_MIN_BINS = 5
SR_TRACK_STAT     = 'median'
SR_PEAK_METHOD    = 'max'       # narrow lines: parabolic interpolation of the maximum
SR_SMOOTH_BINS    = 1           # no smoothing for narrow lines
