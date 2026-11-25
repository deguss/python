"""
cfg_pulses.py -- settings for the search of periodic rectangular pulses (2 s ON / 8 s OFF).
Everything not set here is taken from cfg_schumann.py (DATA_ROOT, filters of the daily analysis, ...).

    python run_pulses.py
"""
from cfg_schumann import *

# sample clock: 1.25 MHz / 416.  Confirmed by the pulses themselves (their phase is constant within a file
# only with this rate, but drifts by 0.16 % with 3000 Hz) and by the mains lines.
FS = 1250e3 / 416

PULSE_DIR        = 'pulses'      # sub-folder of OUTPUT_DIR
PULSE_PERIOD_S   = 10.0          # repetition period
PULSE_LEN_S      = 2.0           # length of the ON state
PULSE_LEN_TOL_S  = 0.4           # accepted deviation of the pulse length (candidate pairs)
PULSE_CHANNEL    = 'By'          # detection channel: 'By' or 'Bx' (the other one is still evaluated)
PULSE_LP_HZ      = 25.0          # zero-phase low-pass before detection
PULSE_DEC        = 5             # decimation after the low-pass (300 Hz -> 3.3 ms; edges are interpolated)
PULSE_DESPIKE_S  = 0.3           # median-filter length: removes sferic spikes, keeps the steps
PULSE_SIGMA_S    = 0.03          # width of the derivative-of-Gaussian edge filter [s]
PULSE_MIN_STEP_PT = 3.5          # minimum step height [pT] ...
PULSE_K_SIGMA    = 5.0            # ... and at least this many times the noise (robust, per file)
PULSE_AMP_RATIO  = 3.0           # the two edges of a pulse may differ in size by at most this factor
PULSE_PHASE_GATE_S = 0.5         # falling edge must be within +-this of the dominant phase modulo the period
PULSE_CONTEXT_S  = 30.0          # context taken from neighbouring files [s]
PULSE_FIGSIZE    = (16, 11)
PULSE_DPI        = 120
PULSE_LEVEL_FS   = 20.0          # sample rate of the slow 'level' series used for the slot test [Hz]
PULSE_GUARD_S    = 0.35          # guard time around the edges in the slot test [s]
PULSE_OFFWIN_S   = 0.85          # length of the OFF windows before / after the pulse [s]
PULSE_SLOT_K     = 3.0           # slot accepted if |ON-OFF step| >= K * noise and the polarity fits the neighbours
PULSE_SLOT_K_STRICT = 5.0        # ... or >= this many sigma when there is no edge-resolved pulse nearby
PULSE_SLOT_MIN_PT = 2.0          # absolute minimum of the slot threshold [pT]
PULSE_SIGN_WINDOW_S = 1800.0     # neighbourhood for the polarity of the ON-OFF step [s]
