# ADS1256 Python tools

This folder contains several standalone Tkinter tools for the ADS1256 data
logger. The notes below describe what the Python code currently does; the
firmware source is not in this folder, so command effects and firmware-side
parsing are not independently verified here.

## Live USB client (`main.py`)

Run `main.py` to start the current live client. Its `__main__` block creates a
Tk window, attaches `USBserial` as `window.usb` and `Data` as `window.data`,
then enters Tk's event loop.

The live data path is:

1. `USBserial.serial_ports()` lists serial ports. `openSerial()` opens the
   selected port with a 3-second timeout, resets the sample buffer without
   clearing pending serial input, and starts `timerCallBack()`.
2. `timerCallBack()` runs on Tk's main thread and polls every 20 ms using
   `window.after()`. Incoming bytes are accumulated in a persistent receive
   buffer; a frame is parsed only after its complete 12-byte header and
   `length * channels * 4` payload are available.
3. The header contains `length` (uint16 samples per channel), `sps` (uint16
   sample rate), `epochtime` (uint32), `gain` (uint8), `channels` (uint8),
   and two reserved bytes. The payload is `length * channels` signed 32-bit
   integers in sample-major interleaved order (X0, Y0, X1, Y1, ...), converted
   to millivolts with `raw / 2**23 * 5000`.
4. `addSamples()` appends each converted payload array to `cbuf`, a deque
   whose maximum length is `BUFFERSIZE` (`50 * 60`). That limit counts
   appended arrays/packets, not individual samples.
5. `Data.initTimer()` schedules `Data.updatePlot()` every 500 ms on Tk's main
   thread. Up to four channels (X, Y, Z, A) share the time-series and
   amplitude-spectrum axes, each with a distinct color and legend entry.
   Plot legends are pinned to the upper-left corner rather than automatically
   relocating to avoid plotted data.
   Spectrograms use a separate subplot and analysis buffer per channel. The
   displayed time-series trace is capped at 5,000 points without downsampling
   the received arrays retained in `cbuf`.

Relevant functions in `main.py`: `USBserial.openSerial`,
`USBserial.timerCallBack`, `USBserial.addSamples`, `USBserial.resetBuf`,
`USBserial.command_ADS`, `USBserial.query_ADS`, `USBserial.set_command`,
`USBserial.get_command`, `USBserial.update`, `Data.initTimer`, and
`Data.updatePlot`.

### Commands the GUI sends

`command_ADS(cmd)` writes `cmd.encode('utf-8')` directly to the serial port;
the Python code adds no newline or other terminator. The GUI sends:

| Command | Where/how it is used |
| --- | --- |
| `CONF:CHAN?` | `get_command()` query; returned bytes are converted to `int`. |
| `CONF:SPS?` | `get_command()` query; returned bytes are converted to `int`. |
| `CONF:RANGE?` | `get_command()` query; returns the differential full-scale range in mV. |
| `CONF:CHAN <n>` | `set_command()` writes the selected channel value (`1`, `2`, or `4`). |
| `CONF:SPS <n>` | `set_command()` writes the selected numeric sample-rate key. |
| `CONF:RANGE <mV>` | `set_command()` writes `5000`, `2500`, `1250`, `625`, `312`, `156`, or `78`. |
| `INIT:DLOG` | `update("start")`, when the internal SD-card checkbox is selected. |
| `INIT:ELOG` | `update("start")`, when the computer-via-USB checkbox is selected. |
| `ABOR:DLOG` | `update("stop")`, when the internal SD-card checkbox is selected. |
| `ABOR:ELOG` | `update("stop")`, when the computer-via-USB checkbox is selected. |
| `*RST` | Reset button sends this command and then closes the serial port. |

The **Start recording** button is enabled only while the serial port is open
and at least one recording destination (internal SD card or USB) is selected.
The settings **set** button calls `USBserial.set_command()`, which sends
`CONF:CHAN <n>`, `CONF:SPS <n>`, and the selected `CONF:RANGE <mV>` to firmware.
The voltage-range selector represents ±mV differential full scale; its values
map to PGA gains 1, 2, 4, 8, 16, 32, and 64 respectively. Python does not
directly configure the ADS1256 multiplexer; channel sequencing and MUX
register writes must happen in firmware. This client code does not identify
which firmware function performs those register writes.

For queries, `query_ADS()` writes the query and waits 100 ms for a reply. It
does not clear pending input and refuses to query while USB recording is
active or when sample bytes are already pending, because the protocol does
not distinguish query replies from binary sample data. The Python code does
not define the response framing, validate the response, or establish that
100 ms is sufficient.

The displayed sample-rate labels are mapped in `USBserial.initUI()`:
`2` is shown as `2.5Hz`, `5` as `5Hz`, `10` as `10Hz`, `15` as `15Hz`,
`25` as `25Hz`, `30` as `30Hz`, `50` as `50Hz`, `60` as `60Hz`,
`100` as `100Hz`, `500` as `500Hz`, `1000` as `1kHz`, `2000` as `2kHz`,
`3750` as `3.75kHz`, `7500` as `7.5kHz`, `15000` as `15kHz`, and `30000`
as `30kHz`. The selected numeric key, not the label, is sent in `CONF:SPS`.

### Current UI gaps visible in code

In `main.py`, `USBserial.openFile()` remains a placeholder. The live plot
starts maximized when supported by the platform window manager. It supports
selectable time windows, autoscaling, a major grid, and a **Clear data**
control. The `Plot options` frame is below the configuration controls. It
offers checkboxes for amplitude spectrum, histogram, and spectrogram. The
time series is always shown; spectrum and histogram are mutually exclusive
right-hand panels, so at most two plots are visible. With neither selected,
the time series uses the full plot width. The histogram uses the same
selected time window as the time series.

The spectrum window selector offers 10 seconds, 30 seconds, 60 seconds, 3 minutes,
5 minutes, and 10 minutes. Each selection uses that entire trailing interval
of full-resolution buffered samples. The `Save spectra PNG` and
`Save timeseries PNG` checkboxes save snapshots every minute; the spectrum
uses the selected spectrum interval and the time series uses its selected
window. These two recurring saves target UTC minute boundaries (`:00`) and
include a numeric suffix if a timestamped file already exists.
`Save spectrogram every hour` saves the accumulated spectrogram once per
hour. The first enabled save option prompts for an output directory, which is
reused by the other save options.

The **Save raw data (.bin)** control writes incoming USB frames in the same
12-byte-header/interleaved-int32 format as the device and creates a
same-basename `.txt` sidecar with start date/time, epoch, sample rate, channel
count, and per-channel gain. Its start time applies the firmware's 27-second
epoch correction, consistent with the bundled sample recording.

The spectrogram is a separate window with an independent subplot per channel.
It starts at the beginning of each
USB capture session (UTC). It waits for the first 20 seconds of samples, then
adds a spectral row every 10 seconds using overlapping 20-second Hann-window
FFTs (0.05 Hz bin spacing before display reduction), providing 20x finer
frequency spacing than the earlier one-second FFT. The displayed frequency
range is capped at 25 Hz and the spectrogram uses `viridis`. FFT work runs in
a worker thread. Raw samples for only the unfinished analysis window are
retained in memory; every completed session row is spooled to a temporary
file, while the rendered image is reduced to at most 2,000 time rows. This
preserves the full session record without unbounded plot-image memory. Its
x-axis communicates total elapsed duration, the left edge is marked with the
UTC start time (`HH:MM`), and its title includes the UTC start date.
**Clear data** clears the in-memory time-series and starts a fresh
spectrogram session; it does not delete saved files.

The optional **Low-pass filter** applies a sixth-order elliptic SOS filter to
the plotted time series and to spectrum, histogram, and spectrogram analysis.
The cutoff defaults to 25.0 Hz and must be below half the selected sample
rate; invalid values are reported in the options panel and suppress the
filtered trace rather than silently displaying unfiltered data. Filtered
time-series redraws run once per second. Histogram mean (`mu`) and standard
deviation (`sigma`) are computed on the initial histogram and then at most
once every five seconds. Time-series and spectrum channels use red, blue,
green, and magenta for X, Y, Z, and A respectively. Empty-buffer status polling does not overwrite the
sample-rate selector; the reported rate is read from settings or sample
frames. SciPy is required by the live client for the elliptic filter feature.

## Offline binary analysis (`binPlotter.py`)

Run `binPlotter.py` to load a `.bin` recording, optionally load a same-basename
`.txt` log, inspect block timing, and plot a selected time range. Its current
reader still expects a single-channel 12-byte `'<HHIBBH'` header followed by
`length` int32 values; multichannel recordings are handled by the live client.
`BinPlotterApp.read_blocks_thread()` builds time and value arrays, checks
timestamp drift, and writes `_times.dat`, `_values.dat`, and a `.npz` metadata
file. `plot_data()` supports time-series plotting and, for a selected span,
an amplitude spectrum or spectrogram. It displays plots interactively; the
code does not save these plots as PNG files.

`load_npz.py` is a separate `.npz` variable viewer with an optional
interactive Python shell and test-signal analysis. `helper.py` contains
`epoch_to_datetime()`, which subtracts 27 seconds before converting the epoch.

## Other serial examples

`menu.py` and `usb_serial.py` are separate runnable GUI examples, not the
entry point used by `main.py`. Their serial readers unpack a different header,
`'<HHIHBB'` (including `time`, `res16`, `res8`, and `channels` fields).
Do not assume that layout is interchangeable with the `main.py` / `binPlotter.py`
layout without checking which firmware build is connected.
