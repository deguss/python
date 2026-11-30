import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import (FigureCanvasTkAgg, NavigationToolbar2Tk)
import numpy as np
import tkinter as tk
from tkinter import ttk
import collections
import datetime as dt
import os
import queue
import struct
import threading
import time
from tkinter import filedialog, messagebox


BUFFERSIZE=50*60
FIXED_FORMAT_STR = '<HHIBBH'
HEADER_SIZE = struct.calcsize(FIXED_FORMAT_STR)
MAX_DISPLAY_POINTS = 5000
TRACE_COLOR = 'red'
MAX_SPECTROGRAM_BINS = 512
SPECTRUM_WINDOWS = {
    "10s": 10,
    "60s": 60,
    "3min": 3 * 60,
    "5min": 5 * 60,
    "10min": 10 * 60,
}
PLOT_WINDOW_SECONDS = {
    "10s": 10,
    "30s": 30,
    "1min": 60,
    "3min": 3 * 60,
    "10min": 10 * 60,
    "30min": 30 * 60,
    "1h": 60 * 60,
    "3h": 3 * 60 * 60,
    "6h": 6 * 60 * 60,
    "12h": 12 * 60 * 60,
    "24h": 24 * 60 * 60,
}
from serial.tools.list_ports import comports
import serial
import serial.tools.list_ports


def extract_complete_frames(rx_buffer):
    """Consume complete protocol frames, leaving any partial frame buffered."""
    frames = []
    consumed = 0
    while len(rx_buffer) - consumed >= HEADER_SIZE:
        header = struct.unpack_from(FIXED_FORMAT_STR, rx_buffer, consumed)
        length = header[0]
        payload_start = consumed + HEADER_SIZE
        frame_end = payload_start + length * np.dtype('<i4').itemsize
        if len(rx_buffer) < frame_end:
            break
        payload = bytes(rx_buffer[payload_start:frame_end])
        samples = np.frombuffer(payload, dtype='<i4').copy()
        frames.append((header, samples))
        consumed = frame_end
    if consumed:
        del rx_buffer[:consumed]
    return frames


def latest_samples(chunks, sps, duration):
    """Return full-resolution samples from the requested trailing time window."""
    if sps <= 0 or duration <= 0:
        return np.array([], dtype=float)
    if not chunks:
        return np.array([], dtype=float)
    sample_count = max(1, int(sps * duration))
    selected = []
    remaining = sample_count
    for chunk in reversed(chunks):
        samples = np.asarray(chunk).reshape(-1)
        if samples.size == 0:
            continue
        selected.append(samples[-remaining:])
        remaining -= min(samples.size, remaining)
        if remaining == 0:
            break
    return np.concatenate(selected[::-1]) if selected else np.array([], dtype=float)


def parse_interval_seconds(value):
    return SPECTRUM_WINDOWS[value]


def calculate_spectrum(samples, sps):
    """Return frequency and window-corrected amplitude arrays."""
    centered = samples - np.mean(samples)
    window = np.hanning(samples.size)
    correction = np.sqrt(np.mean(window**2))
    yf = np.fft.rfft(centered * window) / correction
    frequencies = np.fft.rfftfreq(samples.size, 1.0 / sps)
    magnitude = np.clip(
        20 * np.log10(np.maximum(np.abs(yf), 1e-12)), -120, None)
    return frequencies, magnitude


def calculate_spectrogram(samples, sps, max_bins=MAX_SPECTROGRAM_BINS):
    """Calculate one-second FFT columns, reducing bins for a compact display."""
    segment_size = max(2, int(round(sps)))
    segment_count = samples.size // segment_size
    if segment_count < 2:
        return np.array([]), np.array([]), np.empty((0, 0))

    segments = samples[-segment_count * segment_size:].reshape(
        segment_count, segment_size)
    window = np.hanning(segment_size)
    magnitudes = []
    for segment in segments:
        spectrum = np.abs(np.fft.rfft((segment - segment.mean()) * window))
        stride = max(1, int(np.ceil(spectrum.size / max_bins)))
        magnitudes.append(np.maximum.reduceat(spectrum, np.arange(0, spectrum.size, stride)))
    magnitudes = np.asarray(magnitudes)
    frequencies = np.fft.rfftfreq(segment_size, 1.0 / sps)
    stride = max(1, int(np.ceil(frequencies.size / max_bins)))
    frequencies = frequencies[::stride][:magnitudes.shape[1]]
    times = (np.arange(segment_count) + 0.5) * segment_size / sps
    magnitude_db = np.clip(
        20 * np.log10(np.maximum(magnitudes.T, 1e-12)), -120, None)
    return times, frequencies, magnitude_db


def calculate_minute_spectrum(samples, sps):
    """Reduce a complete minute to one average 1-second spectral row."""
    _, frequencies, magnitude_db = calculate_spectrogram(samples, sps)
    if magnitude_db.size == 0:
        return frequencies, np.array([])
    return frequencies, np.mean(magnitude_db, axis=1)


def build_histogram(chunks, sps, duration, bins=100):
    samples = latest_samples(chunks, sps, duration)
    counts, edges = np.histogram(samples, bins=bins)
    return counts, edges


def calculate_histogram(samples, bins=100):
    return np.histogram(samples, bins=bins)


def format_elapsed(seconds):
    seconds = int(seconds)
    units = []
    for name, scale in (("day", 86400), ("h", 3600), ("min", 60)):
        count, seconds = divmod(seconds, scale)
        if count:
            units.append(f"{count} {name}{'s' if name == 'day' and count != 1 else ''}")
    if seconds or not units:
        units.append(f"{seconds} s")
    return " ".join(units)


class SessionSpectrogramBuffer:
    """Retain only the incomplete minute of samples and emit complete minutes."""
    def __init__(self, sps, started_utc=None):
        self.started_utc = started_utc or dt.datetime.now(dt.timezone.utc)
        self.reset(sps, self.started_utc)

    def reset(self, sps, started_utc=None):
        self.sps = float(sps)
        self.started_utc = started_utc or dt.datetime.now(dt.timezone.utc)
        self.minute_samples = max(1, int(round(self.sps * 60)))
        self.pending_chunks = []
        self.pending_count = 0
        self.completed_minutes = 0

    def add_samples(self, samples):
        samples = np.asarray(samples).reshape(-1)
        completed = []
        offset = 0
        while offset < samples.size:
            amount = min(
                self.minute_samples - self.pending_count,
                samples.size - offset)
            self.pending_chunks.append(samples[offset:offset + amount])
            self.pending_count += amount
            offset += amount
            if self.pending_count == self.minute_samples:
                minute = np.concatenate(self.pending_chunks)
                self.completed_minutes += 1
                completed.append((self.completed_minutes, minute))
                self.pending_chunks = []
                self.pending_count = 0
        return completed


def build_rolling_trace(chunks, sps, duration, max_points=MAX_DISPLAY_POINTS):
    """Build a bounded display trace without reducing the retained raw samples."""
    if sps <= 0 or duration <= 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    arrays = [np.asarray(chunk).reshape(-1) for chunk in chunks]
    total_samples = sum(samples.size for samples in arrays)
    if total_samples == 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    if max_points <= 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    window_samples = min(total_samples, max(1, int(sps * duration)))
    point_count = min(window_samples, max_points)
    indices = np.linspace(0, window_samples - 1, num=point_count, dtype=int)
    displayed = np.empty(point_count, dtype=arrays[-1].dtype)
    window_start = total_samples - window_samples
    offset = 0
    for samples in arrays:
        chunk_end = offset + samples.size
        selected_start = max(offset, window_start)
        selected_end = min(chunk_end, total_samples)
        if selected_start < selected_end:
            relative_start = selected_start - window_start
            relative_end = selected_end - window_start
            first = np.searchsorted(indices, relative_start, side='left')
            last = np.searchsorted(indices, relative_end, side='left')
            displayed[first:last] = samples[
                window_start + indices[first:last] - offset]
        offset = chunk_end
        if offset >= total_samples:
            break
    times = (indices - (window_samples - 1)) / float(sps)
    return times, displayed


#----------------------------------------------------------
class USBserial(tk.Frame):
#----------------------------------------------------------
    def __init__(self, window):
        self.window = window
                
        self.timeout=0
        self.ser = None  # Initialize serial port object
        self.cnt=0
        self.cbuf=collections.deque(maxlen=BUFFERSIZE) #reinit circ buffer
        self.length=0
        self.sps=0                 
        self.ofname='nr_data'
        self.ofhandle=None
        self.ports=[]
        self.streaming = False
        self._rx_buffer = bytearray()
        self._poll_id = None


        menubar = tk.Menu(self.window)
        self.window.config(menu=menubar)

        # Create a "Connect" Menu
        connect_menu = tk.Menu(menubar,  tearoff=0)
        menubar.add_cascade(label="Connect", menu=connect_menu)

        self.port = tk.StringVar()
        for s in self.serial_ports():
            connect_menu.add_radiobutton(label=s, variable=self.port, command=lambda s=s: self.openSerial(s))
        connect_menu.add_separator()
        connect_menu.add_command(label="close ports", command=self.serClose)

        # Create a "Analyze" Menu
        analyze_menu = tk.Menu(menubar,  tearoff=0)
        menubar.add_cascade(label="Analyze", menu=analyze_menu)
        analyze_menu.add_command(label="open data file", command=self.openFile)

        # Create a "Help" Menu
        help_menu = tk.Menu(menubar,  tearoff=0)
        menubar.add_cascade(label="Help", menu=help_menu)
        help_menu.add_command(label="About", command=self.show_about)
        

    def initUI(self):
        self.frequency_map = {
            2: "2.5Hz",
            5: "5Hz",
            10: "10Hz",
            15: "15Hz",
            25: "25Hz",
            30: "30Hz",
            50: "50Hz",
            60: "60Hz",
            100: "100Hz",
            500: "500Hz",
            1000: "1kHz",
            2000: "2kHz",
            3750: "3.75kHz",
            7500: "7.5kHz",
            15000: "15kHz",
            30000: "30kHz",
        }
        self.channel_map = {
            1: "1",
            2: "2",
            4: "4"
        }
        self.frame = tk.Frame(master=self.window, height=250, width=250, highlightbackground="gray", highlightthickness=1)
        self.frame.grid(row=0, column=0, padx=10, pady=10, sticky='new')
        self.frame.grid_propagate(0)  
        
        self.title = tk.Label(self.frame, text="configuration", font=("Arial", 16)) #title
        self.title.grid(row=1, column=0, columnspan=5, sticky='nsew') # Add sticky='nsew' to make the frame fill the space

        self.label2 = tk.Label(self.frame, text="time: ")
        self.label2.grid(row=6, column=0, sticky='E')
        self.l2 = tk.Label(self.frame, text="    ", font=("Arial", 16))
        self.l2.grid(row=6, column=1, sticky='W')

        self.label1 = tk.Label(self.frame, text="channels: ")
        self.label1.grid(row=6, column=0, sticky='E')
        self.channelbox = ttk.Combobox(self.frame, values=list(self.channel_map.values()), width=2)
        self.channelbox.current(0)
        #self.channelbox.bind('<<ComboboxSelected>>',self.update);
        self.channelbox.grid(row=6, column=1, sticky='W')

        self.label3 = tk.Label(self.frame, text="sample rate: ")
        self.label3.grid(row=7, column=0, sticky='E')
        self.spsbox = ttk.Combobox(self.frame, values=list(self.frequency_map.values()), width=7)
        self.spsbox.current(2)
        self.spsbox.grid(row=7, column=1, sticky='W')            

        self.check1var = tk.IntVar()
        self.check1Button = tk.Checkbutton(self.frame, variable=self.check1var, text="record to internal SD-card [DLOG]")
        self.check1Button.grid(row=8, columnspan=2, sticky='W', padx=10, pady=0)
        self.check2var = tk.IntVar()
        self.check2Button = tk.Checkbutton(self.frame, variable=self.check2var, text="record to computer via USB [ELOG]")
        self.check2Button.grid(row=9, columnspan=2, sticky='W', padx=10, pady=0)

        self.label3 = tk.Label(self.frame, text="settings")
        self.label3.grid(row=11, column=0, sticky='E')
        self.act3Button = tk.Button(self.frame, text="get", command= lambda: self.get_command())
        self.act3Button.grid(row=11, column=1, sticky='W', padx=10, pady=5)
        self.act4Button = tk.Button(self.frame, text="set", command= lambda: self.set_command())
        self.act4Button.grid(row=11, column=1, sticky='N', padx=10, pady=5)
        self.act5Button = tk.Button(self.frame, text="*RST", command= lambda: (self.command_ADS("*RST"), self.serClose()))
        self.act5Button.grid(row=11, column=1, sticky='E', padx=10, pady=5)        

        self.label4 = tk.Label(self.frame, text="received values: ")
        self.label4.grid(row=10, column=0, sticky='E')
        self.l4 = tk.Label(self.frame, text="    ", font=("Arial", 12))
        self.l4.grid(row=10, column=1, sticky='W')

        self.act1Button = tk.Button(self.frame, text="start recording", command= lambda: self.update("start"), state=tk.DISABLED)
        self.act1Button.grid(row=14, column=0, sticky='E', padx=10, pady=5)
        self.act2Button = tk.Button(self.frame, text="stop all recording", command= lambda: self.update("stop"))
        self.act2Button.grid(row=14, column=1, sticky='E', padx=10, pady=5)

        self.msgLabel = tk.Label(self.frame, text="")
        self.msgLabel.grid(row=15, column=0, columnspan=5, sticky='W')

        self.get_command()

    def openFile(self):
        pass

    def deinitUI(self):
        if hasattr(self, 'frame') and self.frame.winfo_exists():
            self.frame.destroy()

    def serial_ports(self):    
        return serial.tools.list_ports.comports()

    def command_ADS(self, cmd):
        self.msg(cmd)
        self.ser.write(cmd.encode('utf-8'))

    def query_ADS(self, cmd):
        if not self.isSerOpen():
            raise RuntimeError("Serial port is not open")
        if self.streaming:
            raise RuntimeError("Stop USB recording before querying settings")
        if self._rx_buffer or self.ser.inWaiting():
            raise RuntimeError("Pending sample data; query was not sent")
        self.command_ADS(cmd)
        time.sleep(0.1)
        if (self.ser.inWaiting() > 0):
            return self.ser.read(self.ser.inWaiting())
        return 0

    def set_command(self):
        if self.streaming:
            self.msg("Stop USB recording before changing settings")
            return
        channel_selected_value = self.channelbox.get()            
        channel_index = self.channelbox['values'].index(channel_selected_value)  # Find the index of the selected value
        channel_value = list(self.channel_map.values())[channel_index]        
        print("sending command ", f'CONF:CHAN {channel_value}')
        self.command_ADS(f'CONF:CHAN {channel_value}')
            
    
            
        selected_value = self.spsbox.get()            
        index = self.spsbox['values'].index(selected_value)  # Find the index of the selected value
        value_at_index = list(self.frequency_map.values())[index]
        key_at_index = next(key for key, value in self.frequency_map.items() if value == value_at_index)
        print("sending command ", f'CONF:SPS {key_at_index}')
        time.sleep(0.1)
        self.command_ADS(f'CONF:SPS {key_at_index}')
        self.sps = key_at_index
            

    def get_command(self):
        try:
            chan = int(self.query_ADS("CONF:CHAN?"))
            sps = int(self.query_ADS("CONF:SPS?"))
        except (ValueError, RuntimeError) as e:
            self.msg(f"Could not query settings! {e}")
            return

        self.chan = chan
        self.sps = sps
        print(f'channel number {self.chan} determined.')
        print(f'sample rate {self.sps} determined.')

        if self.sps in self.frequency_map:
            self.spsbox.set(self.frequency_map[self.sps])
        if self.chan in self.channel_map:
            self.channelbox.set(self.channel_map[self.chan])

    
    def update(self, e):                                
        if (e == "start"):
            if (self.check1var.get()):
                self.command_ADS("INIT:DLOG")
            if (self.check2var.get()):
                time.sleep(0.1)
                self.command_ADS("INIT:ELOG")
                self.streaming = True
                self.window.data.startCaptureSession(self.sps)
                self.window.data.initUI()
                
            self.act1Button.config(state=tk.DISABLED)
            
        elif (e == "stop"):
            if (self.check1var.get()):
                self.command_ADS("ABOR:DLOG")
            if (self.check2var.get()):
                time.sleep(0.1)
                self.command_ADS("ABOR:ELOG")
                self.streaming = False
                self.window.data.stopTimer()
                self.window.data.deinitUI()
                self.resetBuf()
                
            self.act1Button.config(state=tk.NORMAL)
            

    def openSerial(self, p):
        pr = str(p).split()[0]
        if (self.isSerOpen() == False): #if not yet open
            try:
                self.ser = serial.Serial(port=pr, timeout=3)
            except serial.SerialException as e:
                self.msg(f'Could not open port! {e}')
                return False

        if (self.ser.is_open):
            self.initUI()
            self.msg(pr+" opened")
            self.act1Button.config(state=tk.NORMAL)
            
            self.resetBuf()
            
            self.timerCallBack()
            return True
        else:
            self.msg(f'Failed to open port {pr}!')
            return False   

  
    def timerCallBack(self):
        if not self.isSerOpen():
            self.msg("Port could not be opened!")
            self.serClose()
            return

        try:
            waiting = self.ser.inWaiting()
            if waiting:
                self._rx_buffer.extend(self.ser.read(waiting))
            frames = extract_complete_frames(self._rx_buffer)
            for header, raw_samples in frames:
                (self.length, self.sps, self.epochtime, self.gain,
                 self.channel, self.res16) = header
                self.addSamples(raw_samples * (5000.0 / 2**23))
                self.cnt += 1
            if frames:
                self.updateStats()
        except serial.SerialException as e:
            self.msg(f"Can not read serial port! {e}")
            self.serClose()
            return
        except (ValueError, struct.error) as e:
            self.msg(f"Can not parse serial data! {e}")

        if self.isSerOpen():
            self._poll_id = self.window.after(20, self.timerCallBack)
            
            
    def saveButtonAction(self):
        if self.ofhandle == None:
            self.ofhandle = open(self.ofname+dt.datetime.strftime(dt.datetime.utcnow(),'%H%M')+'.txt','w')
            self.parent.saveButton.config(text='stop saving data')
        else:
            self.ofhandle.close()
            self.ofhandle = None
            self.parent.saveButton.config(text='start saving data')
        
    def addSamples(self, f):
        self.cbuf.append(f)
        if self.streaming:
            self.window.data.addCaptureSamples(f)
        if self.ofhandle is not None:
            self.ofhandle.write('{} {}\n'.format(dt.datetime.utcnow(),f))

    def resetBuf(self, bufferSize=BUFFERSIZE):
        self.cbuf=collections.deque(maxlen=int(bufferSize)) #reinit circ buffer
        self.idx=0
        self.cnt=0

    def getBuf(self):
        return np.array(list(self.cbuf))

    def updateStats(self):
        if not hasattr(self, 'l4'):
            return
        if (type(self.length) == int):
            self.l4.config(text=f'{self.cnt}x{self.length}')
            self.act1Button.configure(state=tk.NORMAL)
                
        else:
            self.l4.config(text="")
        
    def msg(self, mess):
        if hasattr(self, 'msgLabel'):
            self.msgLabel.config(text=mess[:50])
            if '?' in mess or '!' in mess:
                self.msgLabel.config(fg="red")
            else:
                self.msgLabel.config(fg="green")
        else:
            print("\n"+mess+"\n")

    def isSerOpen(self):
        try:
            if(self.ser.is_open):
                return True
            else:
                return False
        except:
            return False
         


    def serClose(self):
        if self._poll_id is not None:
            self.window.after_cancel(self._poll_id)
            self._poll_id = None
        if (self.isSerOpen()):
            self.ser.close()
        if (self.port.get() != ""):
            pr = self.port.get().split()[0]
            self.port.set("")
            print(f'{pr} closed')            
            
        self.msg("port closed")
        self.resetBuf()
        self._rx_buffer.clear()
        self.streaming = False
        self.idx=0
        self.cnt=0
        self.sps=""
        self.length=""
        self.updateStats()
        
        self.deinitUI()
        self.window.data.deinitUI()


    def show_about(self):
        messagebox.showinfo("About", "precise data instruments\nVersion 1.0\n© 2025 Daniel Piri")



UPDATE_RATE = 500
#----------------------------------------------------------
class Data(tk.Frame):
#----------------------------------------------------------    
    def __init__(self, window):
        self.window = window
        self.timer_id = None
        self.spectrum_visible = False
        self.secondary_view = None
        self.save_timers = {}
        self.spectrum_output_dir = None
        self.spectrum_export_fig = Figure(figsize=(8, 5))
        self.spectrogram_window = None
        self.spectrogram_fig = None
        self.spectrogram_ax = None
        self.spectrogram_canvas = None
        self.spectrogram_colorbar = None
        self._analysis_queue = queue.Queue()
        self._analysis_busy = False
        self._analysis_pending = collections.deque()
        self._analysis_poll_id = None
        self._save_after_spectrum = False
        self._generation = 0
        self._session_generation = 0
        self._session_buffer = None
        self._session_active = False
        self._session_rows = []

    def initUI(self):
        self.frame = tk.Frame(master=self.window, height=600, width=1200, highlightbackground="gray", highlightthickness=1)
        self.frame.grid(row=0, column=1, rowspan=2, padx=10, pady=10, sticky='nsew')
        self.frame.grid_columnconfigure(0, weight=1)
        self.frame.grid_rowconfigure(3, weight=1)
        self.options_frame = tk.LabelFrame(
            self.window, text="Plot options", padx=8, pady=6)
        self.options_frame.grid(row=1, column=0, padx=10, pady=(0, 10), sticky='new')

        self.fig = Figure(figsize=(12, 6))
        self.canvas = None
        self._rebuildPlotAxes()
        
        self.windowbox = ttk.Combobox(
            self.options_frame, values=list(PLOT_WINDOW_SECONDS), width=7, state='readonly')
        self.windowbox.current(0)
        self.windowbox.bind('<<ComboboxSelected>>', self.update)
        tk.Label(self.options_frame, text="Time window").grid(
            row=0, column=0, sticky='w')
        self.windowbox.grid(row=0, column=1, sticky='w')

        self.autoscaley = tk.BooleanVar(value=True)
        self.check1Button = tk.Checkbutton(
            self.options_frame, variable=self.autoscaley, text="Autoscale y")
        self.check1Button.grid(row=1, column=0, columnspan=2, sticky='w')

        self.rstButton = tk.Button(
            self.options_frame, text="Clear data", command=self.clearBuf)
        self.rstButton.grid(row=2, column=0, columnspan=2, sticky='ew', pady=4)
        self.spectrum_var = tk.BooleanVar(value=False)
        self.histogram_var = tk.BooleanVar(value=False)
        self.spectrogram_var = tk.BooleanVar(value=False)
        tk.Checkbutton(
            self.options_frame, text="Amplitude spectrum",
            variable=self.spectrum_var,
            command=lambda: self.toggleSecondaryView('spectrum')).grid(
                row=3, column=0, columnspan=2, sticky='w')
        tk.Checkbutton(
            self.options_frame, text="Histogram",
            variable=self.histogram_var,
            command=lambda: self.toggleSecondaryView('histogram')).grid(
                row=4, column=0, columnspan=2, sticky='w')
        tk.Checkbutton(
            self.options_frame, text="Spectrogram",
            variable=self.spectrogram_var,
            command=self.toggleSpectrogramWindow).grid(
                row=5, column=0, columnspan=2, sticky='w')
        tk.Label(self.options_frame, text="Spectrum window").grid(
            row=6, column=0, sticky='w')
        self.spectrumInterval = ttk.Combobox(
            self.options_frame, values=list(SPECTRUM_WINDOWS),
            width=7, state='readonly')
        self.spectrumInterval.current(0)
        self.spectrumInterval.bind(
            '<<ComboboxSelected>>', self._spectrumWindowChanged)
        self.spectrumInterval.grid(row=6, column=1, sticky='w')
        self.save_spectrum_var = tk.BooleanVar(value=False)
        self.save_timeseries_var = tk.BooleanVar(value=False)
        self.save_spectrogram_var = tk.BooleanVar(value=False)
        tk.Checkbutton(
            self.options_frame, text="Save spectra PNG",
            variable=self.save_spectrum_var,
            command=lambda: self.toggleSaving('spectrum')).grid(
                row=7, column=0, columnspan=2, sticky='w')
        tk.Checkbutton(
            self.options_frame, text="Save timeseries PNG",
            variable=self.save_timeseries_var,
            command=lambda: self.toggleSaving('timeseries')).grid(
                row=8, column=0, columnspan=2, sticky='w')
        tk.Checkbutton(
            self.options_frame, text="Save spectrogram every hour",
            variable=self.save_spectrogram_var,
            command=lambda: self.toggleSaving('spectrogram')).grid(
                row=9, column=0, columnspan=2, sticky='w')

        self.canvas = FigureCanvasTkAgg(self.fig, master=self.frame)
        self.canvas.get_tk_widget().grid(row=3, column=0, columnspan=9, sticky='nsew')
        self.canvas.get_tk_widget().grid_propagate(0)
        self.canvas.draw()

        toolbar = NavigationToolbar2Tk(self.canvas, self.frame, pack_toolbar=False)
        toolbar.update()
        toolbar.grid(row=4, column=0, columnspan=9, sticky='w')

        if self._analysis_busy or self._session_active:
            self._scheduleAnalysisPoll()
        self.initTimer()


    def deinitUI(self):
        self._generation += 1
        self.stopTimer()
        for timer_id in self.save_timers.values():
            self.window.after_cancel(timer_id)
        self.save_timers.clear()
        self.endCaptureSession()
        if self._analysis_poll_id is not None:
            self.window.after_cancel(self._analysis_poll_id)
            self._analysis_poll_id = None
        if self.spectrogram_window is not None and self.spectrogram_window.winfo_exists():
            self.spectrogram_window.destroy()
        self.spectrogram_window = None
        self.spectrogram_fig = None
        self.spectrogram_ax = None
        self.spectrogram_canvas = None
        self.spectrogram_colorbar = None
        self._analysis_pending.clear()
        self._save_after_spectrum = False
        self.secondary_view = None
        self.spectrum_visible = False
        if hasattr(self, 'frame') and self.frame.winfo_exists():
            self.frame.destroy()
        if hasattr(self, 'options_frame') and self.options_frame.winfo_exists():
            self.options_frame.destroy()
        if hasattr(self, 'fig'):
            plt.close(self.fig)

    def update(self, event):
        if self.timer_id is not None:
            self.window.after_cancel(self.timer_id)
            self.timer_id = None
        self.updatePlot()
    
    def initTimer(self):
        self.stopTimer()
        self.timer_id = self.window.after(UPDATE_RATE, self.updatePlot)

    def stopTimer(self):
        if self.timer_id is not None:
            self.window.after_cancel(self.timer_id)
            self.timer_id = None

    def startCaptureSession(self, sps):
        self._session_generation += 1
        self._analysis_pending = collections.deque(
            request for request in self._analysis_pending
            if request[0] != 'session-minute')
        try:
            sps = float(sps)
        except (TypeError, ValueError):
            sps = 0
        self._session_buffer = SessionSpectrogramBuffer(sps)
        self._session_started_utc = self._session_buffer.started_utc
        self._session_rows = []
        self._session_frequencies = None
        self._session_active = True
        self._generation += 1
        self._analysis_pending.clear()
        self._save_after_spectrum = False
        if 'spectrogram' in self.save_timers:
            self.window.after_cancel(self.save_timers.pop('spectrogram'))
            self._scheduleSave('spectrogram')
        if self.spectrogram_ax is not None:
            self._renderSessionSpectrogram()
        if hasattr(self, 'frame') and self.frame.winfo_exists():
            self._scheduleAnalysisPoll()

    def addCaptureSamples(self, samples):
        if not self._session_active or self._session_buffer is None:
            return
        try:
            actual_sps = float(self.window.usb.sps)
        except (TypeError, ValueError):
            actual_sps = self._session_buffer.sps
        if (actual_sps > 0 and actual_sps != self._session_buffer.sps and
                self._session_buffer.completed_minutes == 0 and
                self._session_buffer.pending_count == 0):
            self._session_buffer.reset(
                actual_sps, self._session_started_utc)
        for minute, minute_samples in self._session_buffer.add_samples(samples):
            request = (
                'session-minute', minute, minute_samples,
                self._session_buffer.sps, self._session_generation)
            self._queueAnalysis(request, preserve=True)

    def endCaptureSession(self):
        self._session_generation += 1
        self._session_active = False
        self._session_buffer = None
        self._session_rows = []
        self._session_frequencies = None

    def _queueAnalysis(self, request, preserve=False):
        if self._analysis_busy:
            if preserve:
                self._analysis_pending.append(request)
            return
        self._startAnalysis(request)
        
            
    def updatePlot(self):
        if not hasattr(self, 'fig') or not self.frame.winfo_exists():
            return
        try:
            sps = float(self.window.usb.sps)
        except (TypeError, ValueError):
            sps = 0
        duration = self.getWindowSeconds()
        x, y = build_rolling_trace(self.window.usb.cbuf, sps, duration)
        self.line1.set_data(x, y)
        self.ax.set_xlim(-duration, 0)
        if self.autoscaley.get() and y.size:
            self.ax.relim()
            self.ax.autoscale_view(scalex=False, scaley=True)
        if self.secondary_view == 'spectrum':
            self._requestAnalysis('spectrum', self.getSpectrumSeconds())
        elif self.secondary_view == 'histogram':
            self._requestAnalysis('histogram', duration)
        self.canvas.draw_idle()
        self.timer_id = self.window.after(UPDATE_RATE, self.updatePlot)

    def clearBuf(self):
        self.window.usb.resetBuf()
        try:
            sps = float(self.window.usb.sps)
        except (TypeError, ValueError):
            sps = 0
        self.startCaptureSession(sps)
        self.line1.set_data([], [])
        if self.spectrum_ax is not None:
            self.spectrum_ax.clear()
            if self.secondary_view == 'spectrum':
                self._styleSpectrumAxes()
        self.canvas.draw_idle()
        self._renderSessionSpectrogram()

    def getWindowSeconds(self):
        return PLOT_WINDOW_SECONDS.get(self.windowbox.get(), 10)

    def getSpectrumSeconds(self):
        return parse_interval_seconds(self.spectrumInterval.get())

    def _rebuildPlotAxes(self):
        self.fig.clear()
        self.spectrum_visible = self.secondary_view == 'spectrum'
        if self.secondary_view is not None:
            self.ax = self.fig.add_subplot(121)
            self.spectrum_ax = self.fig.add_subplot(122)
        else:
            self.ax = self.fig.add_subplot(111)
            self.spectrum_ax = None
        self.line1, = self.ax.plot([], [], '.', color=TRACE_COLOR, markersize=2)
        self.ax.set_xlabel("Time (s)")
        self.ax.set_ylabel("Voltage (mV)")
        self.ax.grid(True, which='major', linestyle='-', linewidth=0.6, alpha=0.7)
        if self.spectrum_ax is not None:
            if self.secondary_view == 'spectrum':
                self._styleSpectrumAxes()
            else:
                self.spectrum_ax.set_xlabel("Voltage (mV)")
                self.spectrum_ax.set_ylabel("Count")
                self.spectrum_ax.set_title("Histogram")
        self.fig.tight_layout()
        if self.canvas is not None and self.canvas.figure is self.fig:
            self.canvas.draw_idle()

    def _styleSpectrumAxes(self):
        self.spectrum_ax.set_title("Amplitude spectrum")
        self.spectrum_ax.set_xlabel("Frequency (Hz)")
        self.spectrum_ax.set_ylabel("Magnitude (dB)")
        self.spectrum_ax.grid(True, which='both', linestyle='--', linewidth=0.5)

    def setSecondaryView(self, view):
        if view not in (None, 'spectrum', 'histogram'):
            raise ValueError(f"Unknown plot view: {view}")
        self.secondary_view = view
        self.spectrum_var.set(view == 'spectrum')
        self.histogram_var.set(view == 'histogram')
        self._rebuildPlotAxes()
        if self.timer_id is not None:
            self.window.after_cancel(self.timer_id)
            self.timer_id = None
        self.updatePlot()

    def toggleSecondaryView(self, view):
        variables = {
            'spectrum': self.spectrum_var,
            'histogram': self.histogram_var,
        }
        self.setSecondaryView(view if variables[view].get() else None)

    def visiblePlotCount(self):
        return 1 + int(self.secondary_view is not None)

    def _applyHistogram(self, data, duration):
        counts, edges = data
        if self.spectrum_ax is None or self.secondary_view != 'histogram':
            return
        self.spectrum_ax.clear()
        self.spectrum_ax.stairs(
            counts, edges, fill=True, color=TRACE_COLOR, alpha=0.75)
        self.spectrum_ax.set_xlabel("Voltage (mV)")
        self.spectrum_ax.set_ylabel("Count")
        self.spectrum_ax.set_title(f"Histogram, latest {format_elapsed(duration)}")
        self.spectrum_ax.grid(True, axis='y', linestyle='--', linewidth=0.5)

    def _spectrumWindowChanged(self, event=None):
        if self.spectrum_visible:
            self._requestAnalysis('spectrum', self.getSpectrumSeconds())

    def _requestAnalysis(self, kind, duration, for_save=False):
        if not hasattr(self, 'frame') or not self.frame.winfo_exists():
            return
        if self._analysis_busy and kind == 'spectrum' and not for_save:
            return
        try:
            sps = float(self.window.usb.sps)
        except (TypeError, ValueError):
            return
        if sps <= 0:
            return
        samples = latest_samples(self.window.usb.cbuf, sps, duration)
        if samples.size < 3:
            return
        if for_save:
            self._save_after_spectrum = True
        request = (kind, duration, samples, sps, self._generation)
        self._queueAnalysis(request, preserve=for_save)

    def _startAnalysis(self, request):
        kind, duration, samples, sps, generation = request
        self._analysis_busy = True
        worker = threading.Thread(
            target=self._calculateAnalysis,
            args=(kind, duration, samples, sps, generation),
            daemon=True)
        worker.start()
        self._scheduleAnalysisPoll()

    def _calculateAnalysis(self, kind, duration, samples, sps, generation):
        try:
            if kind == 'spectrum':
                result = calculate_spectrum(samples, sps)
            elif kind == 'histogram':
                result = calculate_histogram(samples)
            elif kind == 'session-minute':
                result = calculate_minute_spectrum(samples, sps)
            elif kind == 'timeseries':
                result = build_rolling_trace([samples], sps, duration)
            else:
                result = calculate_spectrogram(samples, sps)
            self._analysis_queue.put(
                (kind, duration, sps, generation, result, None))
        except Exception as error:
            self._analysis_queue.put(
                (kind, duration, sps, generation, None, error))

    def _scheduleAnalysisPoll(self):
        if (self._analysis_poll_id is None and hasattr(self, 'frame') and
                self.frame.winfo_exists()):
            self._analysis_poll_id = self.window.after(50, self._pollAnalysis)

    def _pollAnalysis(self):
        self._analysis_poll_id = None
        try:
            result = self._analysis_queue.get_nowait()
        except queue.Empty:
            if self._analysis_busy or self._session_active:
                self._scheduleAnalysisPoll()
            return

        self._analysis_busy = False
        kind, duration, sps, generation, data, error = result
        is_current = (
            generation == self._session_generation if kind == 'session-minute'
            else generation == self._generation)
        if (is_current and hasattr(self, 'frame') and self.frame.winfo_exists()):
            if error is not None:
                self.window.usb.msg(f"Could not calculate {kind}! {error}")
            elif kind == 'spectrum':
                self._applySpectrum(data, sps, duration)
            elif kind == 'histogram':
                self._applyHistogram(data, duration)
            elif kind == 'session-minute':
                self._applySessionMinute(data, sps, duration)

        if self._analysis_pending:
            pending = self._analysis_pending.popleft()
            self._startAnalysis(pending)
        elif self._session_active:
            self._scheduleAnalysisPoll()

    def _applySpectrum(self, data, sps, duration):
        frequencies, magnitude = data
        self._latest_spectrum = (frequencies, magnitude, sps, duration)
        if self.spectrum_ax is not None and self.secondary_view == 'spectrum':
            self.spectrum_ax.clear()
            self.spectrum_ax.plot(
                frequencies, magnitude, color=TRACE_COLOR, linewidth=1)
            self._styleSpectrumAxes()
            self.spectrum_ax.set_title(
                f"Amplitude spectrum, latest {duration}s")
            self.spectrum_ax.set_xlim(0, sps / 2)
            self.spectrum_ax.set_ylim(
                -120, max(0, float(np.max(magnitude)) + 5))
            self.canvas.draw_idle()
        if self._save_after_spectrum:
            self._save_after_spectrum = False
            self._saveSpectrumPng()

    def toggleSaving(self, kind):
        variables = {
            'spectrum': self.save_spectrum_var,
            'timeseries': self.save_timeseries_var,
            'spectrogram': self.save_spectrogram_var,
        }
        variable = variables[kind]
        if variable.get():
            if self.spectrum_output_dir is None:
                directory = filedialog.askdirectory(
                    parent=self.options_frame, title="Choose PNG output folder")
                if not directory:
                    variable.set(False)
                    return
                self.spectrum_output_dir = directory
            self._scheduleSave(kind)
        else:
            timer_id = self.save_timers.pop(kind, None)
            if timer_id is not None:
                self.window.after_cancel(timer_id)
            if kind == 'spectrum':
                self._save_after_spectrum = False

    def _scheduleSave(self, kind):
        delay = 3600 if kind == 'spectrogram' else 60
        self.save_timers[kind] = self.window.after(
            delay * 1000, lambda: self._runSave(kind))

    def _runSave(self, kind):
        self.save_timers.pop(kind, None)
        if kind == 'spectrum':
            self._requestAnalysis(
                'spectrum', self.getSpectrumSeconds(), for_save=True)
        elif kind == 'timeseries':
            self.saveTimeseriesPng()
        else:
            self.saveSpectrogramPng()

        variables = {
            'spectrum': self.save_spectrum_var,
            'timeseries': self.save_timeseries_var,
            'spectrogram': self.save_spectrogram_var,
        }
        if variables[kind].get():
            self._scheduleSave(kind)

    def saveTimeseriesPng(self):
        try:
            sps = float(self.window.usb.sps)
        except (TypeError, ValueError):
            return
        duration = self.getWindowSeconds()
        x, y = build_rolling_trace(self.window.usb.cbuf, sps, duration)
        if y.size == 0:
            return
        figure = Figure(figsize=(10, 5))
        axes = figure.add_subplot(111)
        axes.plot(x, y, '.', color=TRACE_COLOR, markersize=2)
        axes.set_xlim(-duration, 0)
        axes.set_xlabel("Time (s)")
        axes.set_ylabel("Voltage (mV)")
        axes.grid(True, which='major')
        filename = dt.datetime.now(dt.timezone.utc).strftime(
            "timeseries_%Y%m%d_%H%M%S_UTC.png")
        self._saveFigure(figure, filename)
        plt.close(figure)

    def _saveFigure(self, figure, filename):
        path = os.path.join(self.spectrum_output_dir, filename)
        try:
            figure.savefig(path)
            self.window.usb.msg(f"Saved {filename}")
        except OSError as error:
            self.window.usb.msg(f"Could not save PNG! {error}")

    def _saveSpectrumPng(self):
        if not hasattr(self, '_latest_spectrum'):
            return
        frequencies, magnitude, sps, duration = self._latest_spectrum
        figure = self.spectrum_export_fig
        axes = figure.add_subplot(111)
        axes.plot(frequencies, magnitude, color=TRACE_COLOR, linewidth=1)
        axes.set_title(f"Amplitude spectrum, latest {duration}s")
        axes.set_xlabel("Frequency (Hz)")
        axes.set_ylabel("Magnitude (dB)")
        axes.set_xlim(0, sps / 2)
        axes.set_ylim(-120, max(0, float(np.max(magnitude)) + 5))
        axes.grid(True, which='both', linestyle='--', linewidth=0.5)
        filename = dt.datetime.now(dt.timezone.utc).strftime(
            "spectrum_%Y%m%d_%H%M%S_UTC.png")
        self._saveFigure(figure, filename)
        figure.clear()

    def openSpectrogramWindow(self):
        if (self.spectrogram_window is not None and
                self.spectrogram_window.winfo_exists()):
            self.spectrogram_window.deiconify()
            self.spectrogram_window.lift()
        else:
            self.spectrogram_window = tk.Toplevel(self.window)
            self.spectrogram_window.title("Live spectrogram")
            self.spectrogram_fig = Figure(figsize=(9, 5))
            self.spectrogram_ax = self.spectrogram_fig.add_subplot(111)
            self.spectrogram_canvas = FigureCanvasTkAgg(
                self.spectrogram_fig, master=self.spectrogram_window)
            self.spectrogram_canvas.get_tk_widget().pack(
                fill=tk.BOTH, expand=True)
            self.spectrogram_window.protocol(
                "WM_DELETE_WINDOW", self._hideSpectrogramWindow)
        self.spectrogram_var.set(True)
        self._renderSessionSpectrogram()

    def toggleSpectrogramWindow(self):
        if self.spectrogram_var.get():
            self.openSpectrogramWindow()
        elif self.spectrogram_window is not None:
            self.spectrogram_window.withdraw()

    def _hideSpectrogramWindow(self):
        if self.spectrogram_window is not None:
            self.spectrogram_window.withdraw()
        self.spectrogram_var.set(False)

    def _applySessionMinute(self, data, sps, minute):
        frequencies, row = data
        if row.size == 0:
            return
        if self._session_frequencies is None:
            self._session_frequencies = frequencies
        elif frequencies.shape != self._session_frequencies.shape or not np.allclose(
                frequencies, self._session_frequencies):
            row = np.interp(
                self._session_frequencies, frequencies, row,
                left=np.nan, right=np.nan)
            frequencies = self._session_frequencies
        self._session_rows.append(row)
        self._renderSessionSpectrogram()

    def _clearSpectrogramPlot(self):
        if self.spectrogram_colorbar is not None:
            self.spectrogram_colorbar.remove()
            self.spectrogram_colorbar = None
        if self.spectrogram_ax is not None:
            self.spectrogram_ax.clear()
            self.spectrogram_canvas.draw_idle()

    def _renderSessionSpectrogram(self):
        if self.spectrogram_ax is None or self._session_buffer is None:
            return
        self._clearSpectrogramPlot()
        started = self._session_started_utc
        self.spectrogram_ax.set_title(
            f"Amplitude spectrogram {started.strftime('%Y-%m-%d')}")
        self.spectrogram_ax.set_xlabel(
            f"Total length: {format_elapsed(len(self._session_rows) * 60)}")
        self.spectrogram_ax.set_ylabel("Frequency (Hz)")
        self.spectrogram_ax.text(
            0.01, 0.99, f"UT {started.strftime('%H:%M')}",
            transform=self.spectrogram_ax.transAxes,
            ha='left', va='top', color='white',
            bbox=dict(facecolor='black', alpha=0.55, edgecolor='none'))
        if not self._session_rows:
            self.spectrogram_ax.text(
                0.5, 0.5, "Waiting for first complete minute",
                transform=self.spectrogram_ax.transAxes,
                ha='center', va='center')
            self.spectrogram_canvas.draw_idle()
            return
        rows = np.asarray(self._session_rows, dtype=np.float32)
        max_frequency = self._session_frequencies[-1]
        self._session_image = self.spectrogram_ax.imshow(
            rows.T, origin='lower', aspect='auto', interpolation='nearest',
            extent=(0, len(rows), 0, max_frequency),
            cmap='magma')
        self.spectrogram_colorbar = self.spectrogram_fig.colorbar(
            self._session_image, ax=self.spectrogram_ax,
            label="Magnitude (dB)")
        self.spectrogram_canvas.draw_idle()

    def saveSpectrogramPng(self):
        if not self._session_rows or self._session_buffer is None:
            return
        figure = Figure(figsize=(10, 5))
        axes = figure.add_subplot(111)
        rows = np.asarray(self._session_rows, dtype=np.float32)
        image = axes.imshow(
            rows.T, origin='lower', aspect='auto', interpolation='nearest',
            extent=(0, len(rows), 0, self._session_frequencies[-1]),
            cmap='magma')
        axes.set_title(
            f"Amplitude spectrogram {self._session_started_utc.strftime('%Y-%m-%d')}")
        axes.set_xlabel(
            f"Total length: {format_elapsed(len(rows) * 60)}")
        axes.set_ylabel("Frequency (Hz)")
        axes.text(
            0.01, 0.99, f"UT {self._session_started_utc.strftime('%H:%M')}",
            transform=axes.transAxes, ha='left', va='top', color='white',
            bbox=dict(facecolor='black', alpha=0.55, edgecolor='none'))
        figure.colorbar(image, ax=axes, label="Magnitude (dB)")
        filename = dt.datetime.now(dt.timezone.utc).strftime(
            "spectrogram_%Y%m%d_%H%M%S_UTC.png")
        self._saveFigure(figure, filename)
        plt.close(figure)
    
       


def maximize_window(window):
    try:
        window.state('zoomed')
        return
    except tk.TclError:
        pass
    try:
        window.attributes('-zoomed', True)
        return
    except tk.TclError:
        window.update_idletasks()
        window.geometry(
            f"{window.winfo_screenwidth()}x{window.winfo_screenheight()}+0+0")


if __name__ == "__main__":
    window = tk.Tk()
    try:
        window.iconbitmap('ic.ico')
    except tk.TclError:
        pass
    window.title("precise data client")
    window.geometry("1500x650+0+0")
    window.grid_rowconfigure(0, weight=1)
    window.grid_columnconfigure(1, weight=1)
    maximize_window(window)

    window.usb = USBserial(window)
    window.data = Data(window)
       
    window.mainloop()

