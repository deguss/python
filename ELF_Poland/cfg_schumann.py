"""
cfg_schumann.py -- settings for the Schumann-resonance analysis (default config).
Edit the values here; cfg_mains.py takes everything from this file and overrides a few settings.
"""

# ---- Input / output ---------------------------------------------------------
DATA_ROOT   = 'bukkos_teto'   # folder containing the YYYYMMDD directories
OUTPUT_DIR  = DATA_ROOT         # base output folder (relative paths are taken relative
                                # to the folder of this script)
SUBDIR_SPECTRA      = 'spectra'
SUBDIR_TIMESERIES   = 'timeseries'
SUBDIR_POLARIZATION = 'polarization'
DAYS = ['20261201'] #None #['20261116', '20261117']              # None = all days found, or e.g. ['20261024', '20261025']
SKIP_EXISTING = False           # True: skip a day if all its PNGs already exist

FS           = 1250e3 / 416          # sampling frequency roughly 3000 [Hz]
FILE_LEN_SEC  = 300.0           # nominal file length [s] (used for gap detection)
MIN_FILE_SEC  = 10.0            # files shorter than this are ignored

# ---- Pre-processing ---------------------------------------------------------
REMOVE_DC     = True            # the calibrated ADC data has a large offset (mid-scale);
                                # offset = mean of the first valid file of the day

# ---- Filtering (applied to spectra, time series and polarization) -----------
# NOTE: both channels get the identical filter, so the phase/angle relation is kept.
FILTER_ZERO_PHASE = True       # True: sosfiltfilt per contiguous block (eliminates phase
                                # distortion & symmetric pre/post-ringing, at cost of block edges);
                                # False: causal sosfilt carrying zi across contiguous files.
                                
HP_ENABLE        = False        # high-pass (removes drift / residual DC)
HP_CUTOFF_HZ     = 0.5          # [Hz]
HP_ORDER         = 2            # Butterworth order

LP_ENABLE        = True         # low-pass
LP_CUTOFF_HZ     = 25.0         # -3 dB corner [Hz]
LP_ORDER         = 4           # Butterworth order (higher = steeper)

NOTCH_ENABLE     = True        # mains hum removal
NOTCH_FREQ_HZ    = 16.67         # fundamental of the mains hum [Hz]
NOTCH_N_HARMONICS = 1           # 3 -> 50, 100, 150 Hz
NOTCH_BW_HZ      = 1.0          # -3 dB width of each notch [Hz]

# Optional pre-filter glitch/step interpolation so sharp spikes don't ring the IIR filter
PREFILTER_CLEAN_GLITCHES = False
PREFILTER_MAD_MULT       = 25.0
PREFILTER_ABS_PT         = 5000.0
PREFILTER_PAD_SEC        = 0.02

# ---- Time-domain spike / transient exclusion --------------------------------
SPIKE_EXCLUDE_ENABLE = False
SPIKE_MAD_MULT       = 20.0       # flag samples where |x - median(x)| > mult * sigma_MAD
SPIKE_ABS_PT         = 5000.0     # or flag samples exceeding this |pT| (None to disable)
SPIKE_DIFF_MAD_MULT  = 25.0       # catch fast steps/glitches via |diff(x)| (None to disable)
SPIKE_PAD_SEC        = 0.05       # guard margin [s] before & after each flagged sample
SPIKE_MAX_SEG_BAD    = 25          # max flagged samples allowed inside one FFT segment
                                  # (0 = drop segment if even 1 sample is flagged)
SPIKE_MASK_TS_PLOT   = True       # NaN-out flagged samples in min/max time-series envelope

# Optional explicit UTC windows to always exclude (e.g. long saturation/recovery tails):
# tuple of (start_utc_str, duration_sec), e.g.:
# SPIKE_EXCLUDE_WINDOWS = (
#     ('2026-11-28 19:39:55', 65.0),
#     ('2026-11-30 20:40:55', 75.0),
# )
SPIKE_EXCLUDE_WINDOWS = ()


# ---- 60-second time series figures ------------------------------------------
TS_1M_ENABLE     = True
SUBDIR_TS_1M     = 'timeseries_1m'
TS_1M_SEC        = 60.0            # chunk duration [s]
TS_1M_MAX_POINTS = 12000           # downsample above this (min/max envelope); ~180k raw at 3 kHz
TS_1M_FIGSIZE    = (14, 5.5)
TS_1M_DPI        = 110

# ---- Spectral estimation ----------------------------------------------------
NFFT          = 2**14           # FFT size [samples]  2**14-> df = FS/NFFT = 0.183 Hz
                                # FFT size 2**16  -> df = FS/NFFT = 0.046 Hz
OVERLAP       = 0.5             # segment overlap, 0 ... <1
WINDOW        = 'hann'          # any scipy.signal window name
DETREND       = 'constant'      # 'constant', 'linear' or False
FMIN          = 0             # plotted frequency range [Hz]
FMAX          = 25.0
SPEC_AVG_SEC  = 60.0            # time resolution of the dynamic spectrum [s]
                                # (PSD segments are averaged within these bins)

# ---- Spectra figure ---------------------------------------------------------
SPEC_FREQ_LOG = False           # log frequency axis for the dynamic spectrum
SPEC_CMAP     = 'viridis'
SPEC_CLIM     = None            # None = auto, COMMON to Bx, By and total (percentiles below),
                                # or (vmin, vmax) in pT/sqrt(Hz), e.g. (1e-1, 1e1)
SPEC_CLIM_PCT = (5, 99.5)       # percentiles used for the auto color range
SPEC_WIDTH_RATIOS = (4, 1.4)    # width of dynamic spectrum : day-spectrum panel
SPEC_FIGSIZE  = (16, 12)
SPEC_DPI      = 120

# ---- Day-spectrum (right-hand ASD panel) ------------------------------------
ASD_STAT      = 'mean'          # 'mean'   = sqrt(mean PSD), dominated by strong bursts
                                # 'median' = median of the 1-min ASDs, robust background
ASD_XLIM      = None            # None = auto, identical for all panels; or (lo, hi) in pT/sqrt(Hz)

# ---- Peak markers on the day spectrum ---------------------------------------
PEAK_ENABLE       = True
PEAK_N            = 3           # number of peaks marked per panel
PEAK_FMIN         = 5         # search range for peaks [Hz]
PEAK_FMAX         = 25
PEAK_MIN_SEP_HZ   = 3         # minimum distance between two marked peaks [Hz]
PEAK_MIN_WIDTH_HZ = 0.0         # 0 = any peak; ~1.0 ignores narrow interference lines
                                # and favours broad resonances (Schumann modes)
PEAK_RANK         = 'prominence'  # 'prominence' or 'height'
PEAK_LABEL        = 'legend'    # 'legend', 'text' (next to marker) or 'both'
PEAK_COLORS       = ('red', 'orange', 'magenta')
PEAK_MARK_SPEC    = True        # also draw small triangles at the left edge of the
                                # dynamic spectra at the peak frequencies
PEAK_TARGETS_HZ   = ()          # () = search peaks automatically; or fixed target frequencies,
                                # e.g. (50, 150, 250): the maximum within +-PEAK_TARGET_TOL_HZ
                                # of each target is marked instead
PEAK_TARGET_TOL_HZ = 1

# ---- Polarization / direction figure ----------------------------------------
POL_ENABLE    = True
POL_FREQS     = None            # None = use the peaks of the TOTAL HORIZONTAL day spectrum,
                                # or a list of centre frequencies, e.g. [7.8, 14.1, 20.3]
POL_BAND_HZ   = 0.1             # width of the analysis band around each frequency [Hz]
POL_AVG_SEC   = 300.0           # averaging time of one direction estimate [s]
                                # (rounded to a multiple of SPEC_AVG_SEC)
POL_MIN_DOP   = 0.2             # use only estimates with degree of polarization >= this (0...1)
POL_WEIGHT    = 'none'          # rose weighting: 'none' (each estimate counts once) or 'power'
POL_ROSE_BINS = 36              # bins on the full 360 deg rose (36 -> 10 deg)
POL_BY_POSITIVE = 'east'        # 'east' or 'west': which way By is positive (check your coil!)
POL_AZIMUTH_OFFSET_DEG = 0.0    # added to the bearing, e.g. magnetic declination if the coils
                                # were aligned to magnetic north, or a known coil rotation
POL_FIGSIZE   = (16, 11)
POL_DPI       = 120
POL_SHOW_ELLIPTICITY = True     # extra row: ellipticity (Stokes V) vs time
POL_SHOW_SCATTER     = True     # extra row: bearing vs band amplitude (test for a two-source mix)
POL_SCATTER_CENTERED = True     # bearing drawn relative to the mean axis (no 0/180 wrap-around)
POL_SCATTER_BINS     = 8        # amplitude bins of the trend line in that scatter plot

# ---- Schumann resonance analysis (heading + peak tracking) ------------------
SR_ENABLE        = True
SR_MODES_HZ      = (7.8, 14.1, 20.3)     # nominal frequencies of the first 3 Schumann modes
SR_SEARCH_HZ     = ((6.3, 9.3), (12.3, 15.8), (18.3, 22.3))   # peak search / fit window per mode
SR_BAND_HZ       = 2.0                   # width of the band around each nominal frequency used
                                         # for bearing and band ASD [Hz]
SR_LINE_MASK     = ((16.67, 0.4),)   # (centre, half-width) [Hz] of man-made lines that
                                         # are cut out of ALL Schumann analyses; () = none.
                                         # half-width >= 0.4 Hz is needed because of the
                                         # leakage of the Hann window (+-2 bins = +-0.37 Hz)
SR_CORRECT_FILTER = True                 # divide PSD by the filter's |H(f)|^2 (compensates the
                                         # low-pass slope near 20 Hz)
SR_AVG_SEC       = 300.0                 # one bearing / band-ASD estimate every ... [s]
SR_MIN_DOP       = 0.2                   # bearing estimates need a degree of polarization >= this
SR_MEAN_BIN_SEC  = 1800.0                # time resolution of the multi-day mean curves [s]
SR_MEAN_STAT     = 'mean'                # band-ASD average over days: 'mean' or 'median'
SR_TRACK_SEC     = 3600.0                # one peak-frequency estimate every ... [s]
SR_TRACK_STAT    = 'median'              # spectrum used for the fit: 'median' (robust against
                                         # lightning bursts) or 'mean' of the 1-min PSDs
SR_TRACK_MIN_BINS = 10                   # minimum number of 1-min PSDs for one estimate
SR_PEAK_METHOD   = 'lorentz'             # 'lorentz' (Lorentzian + linear background) or 'max'
SR_SMOOTH_BINS   = 3                     # PSD smoothing (odd number of bins) before locating the
                                         # maximum; use 1 for narrow lines (mains)
SR_NAME          = 'Schumann'            # names used in the titles / file names of the SR_* plots
SR_MODE_WORD     = 'mode'                # e.g. 'harmonic' for the mains analysis
SUBDIR_SR_HEADING = 'schumann_heading'
SUBDIR_SR_TRACE   = 'schumann_trace'
SUBDIR_SR_CACHE   = 'schumann_cache'     # small .npz per day, used for the multi-day plots
SUBDIR_SR_AMPLITUDE = 'schumann_amplitude'
SR_COMPONENTS    = ('Bx', 'By', 'H')     # components analysed SEPARATELY (amplitude, peak tracking);
                                         # 'H' = total horizontal sqrt(Sxx+Syy). e.g. ('Bx', 'By')
SR_AMP_SHARE_Y   = True                  # same y axis for Bx / By / H in the amplitude plots
SR_AMP_FIGSIZE   = (15, 11)
SR_HEADING_FIGSIZE = (15, 9)
SR_TRACE_FIGSIZE   = (18, 5.5)
SR_DPI             = 120

# ---- Time series figure -----------------------------------------------------
TS_MAX_POINTS = 20000           # max. plotted points per channel and day
                                # (min/max envelope per time bin, so peaks are preserved)
TS_FIGSIZE    = (16, 6)
TS_DPI        = 120

# ---- time-signal segments (run_segments.py) -----------------------------------
# Each segment: start (UTC), dur (s), filter, title.  filter = None (raw, DC removed) | 'config' |
# dict(hp=, lp=, bp=(lo, hi), notch=(f0, bandwidth), order=)  -- applied zero-phase before cutting.
SEGMENTS = (
#    dict(start='2026-11-16 05:30:00', dur=60,  filter=dict(lp=25.0),  title='not yet present'),
#    dict(start='2026-11-16 05:59:30', dur=60,  filter=dict(lp=25.0),  title='0600 turning on'),
#    dict(start='2026-11-16 07:00:00', dur=60, filter=dict(lp=25.0),   title='10s wave chasing'),
#    dict(start='2026-11-16 07:15:00', dur=60, filter=dict(lp=25.0),   title='10s wave chasing'),
#    dict(start='2026-11-16 07:30:00', dur=60, filter=dict(lp=25.0),   title='10s wave chasing'),
 #   dict(start='2026-11-16 17:00:00', dur=60,  filter=dict(lp=25.0),  title='present'),
#    dict(start='2026-11-16 17:30:30', dur=60,  filter=dict(lp=25.0),  title='present'),
#    dict(start='2026-11-16 17:59:30', dur=60, filter=dict(lp=25.0),   title='1800 turning off'),
#    dict(start='2026-11-16 18:05:00', dur=60, filter=dict(lp=25.0),   title='10s wave chasing'),
#    dict(start='2026-11-16 18:30:00', dur=60, filter=dict(lp=25.0),   title='10s wave chasing'),
#    dict(start='2026-11-24 13:07:05', dur=1,  filter=dict(lp=25.0),  title='chasing'),    
#    dict(start='2026-11-27 14:05:00', dur=300,  filter=dict(lp=25.0),  title='chasing'),
#    dict(start='2026-11-28 19:35:00', dur=600,  filter=dict(lp=25.0),  title='chasing'),
#     dict(start='2026-11-30 20:40:00', dur=300,  filter=dict(lp=25.0),  title='chasing'),
     dict(start='2026-12-01 14:00:00', dur=30,  filter=dict(lp=25.0),  title='chasing'),
     dict(start='2026-12-01 16:00:00', dur=15,  filter=dict(lp=25.0),  title='chasing'),
)
SEG_DIR         = 'segments'     # sub-folder of OUTPUT_DIR
SEG_HODOGRAPH   = True           # extra panel: Bx-vs-By trajectory (polarization ellipse)
SEG_SHOW_TOTAL  = False          # extra row: |B horizontal| = sqrt(Bx^2 + By^2)
SEG_REMOVE_DC   = 'segment'      # 'segment' (file mean, then segment mean), 'file' (file mean only), or None
SEG_MAX_POINTS  = 100000         # longer segments are drawn as a min/max envelope
SEG_FIGSIZE     = (15, 7)
SEG_DPI         = 130
