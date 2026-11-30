import struct
import unittest
from contextlib import redirect_stdout
from io import StringIO
from unittest.mock import Mock

import numpy as np

from main import (
    Data,
    USBserial,
    build_histogram,
    build_rolling_trace,
    calculate_spectrogram,
    calculate_spectrum,
    extract_complete_frames,
    format_elapsed,
    latest_samples,
    parse_interval_seconds,
    SessionSpectrogramBuffer,
)


class ReceiveBufferTests(unittest.TestCase):
    def test_partial_header_is_retained_until_complete(self):
        header = struct.pack('<HHIBBH', 2, 100, 1234, 1, 1, 0)
        receive_buffer = bytearray(header[:7])

        self.assertEqual(extract_complete_frames(receive_buffer), [])
        self.assertEqual(receive_buffer, header[:7])

        receive_buffer.extend(header[7:])
        receive_buffer.extend(np.array([1, -2], dtype='<i4').tobytes())
        frames = extract_complete_frames(receive_buffer)

        self.assertEqual(len(frames), 1)
        self.assertEqual(frames[0][0], (2, 100, 1234, 1, 1, 0))
        np.testing.assert_array_equal(frames[0][1], [1, -2])
        self.assertEqual(receive_buffer, b'')

    def test_partial_payload_is_retained_until_complete(self):
        header = struct.pack('<HHIBBH', 2, 100, 1234, 1, 1, 0)
        payload = np.array([3, 4], dtype='<i4').tobytes()
        receive_buffer = bytearray(header + payload[:5])

        self.assertEqual(extract_complete_frames(receive_buffer), [])
        self.assertEqual(receive_buffer, header + payload[:5])

        receive_buffer.extend(payload[5:])
        frames = extract_complete_frames(receive_buffer)

        self.assertEqual(len(frames), 1)
        np.testing.assert_array_equal(frames[0][1], [3, 4])
        self.assertEqual(receive_buffer, b'')


class RollingTraceTests(unittest.TestCase):
    def test_trace_uses_recent_window_and_caps_only_display_points(self):
        samples = np.arange(10000, dtype=float)

        times, displayed = build_rolling_trace(
            [samples], sps=1000, duration=4, max_points=1000)

        self.assertLessEqual(displayed.size, 1000)
        self.assertEqual(displayed[-1], samples[-1])
        self.assertGreaterEqual(displayed[0], 6000)
        self.assertAlmostEqual(times[-1], 0)
        self.assertAlmostEqual(times[0], -3.999)

    def test_trace_downsamples_across_chunk_boundaries(self):
        chunks = [np.arange(10), np.arange(10, 20)]

        times, displayed = build_rolling_trace(
            chunks, sps=10, duration=1, max_points=5)

        np.testing.assert_array_equal(displayed, [10, 12, 14, 16, 19])
        self.assertAlmostEqual(times[0], -0.9)
        self.assertAlmostEqual(times[-1], 0)

    def test_raw_window_retains_full_resolution_across_chunks(self):
        chunks = [np.arange(0, 4), np.arange(4, 10)]

        samples = latest_samples(chunks, sps=2, duration=3)

        np.testing.assert_array_equal(samples, np.arange(4, 10))

    def test_sixty_second_spectrum_uses_sixty_seconds_of_samples(self):
        samples = np.arange(300, dtype=float)
        spectrum_window = latest_samples([samples], sps=5, duration=60)

        self.assertEqual(spectrum_window.size, 300)
        frequencies, _ = calculate_spectrum(spectrum_window, sps=5)
        self.assertAlmostEqual(frequencies[1] - frequencies[0], 1 / 60)

    def test_spectrogram_generates_bounded_time_frequency_grid(self):
        samples = np.sin(np.arange(20 * 100) * (2 * np.pi * 5 / 100))

        times, frequencies, magnitude = calculate_spectrogram(samples, sps=100)

        self.assertEqual(magnitude.shape[1], 20)
        self.assertLessEqual(magnitude.shape[0], 512)
        self.assertGreater(frequencies[-1], 0)
        self.assertAlmostEqual(times[-1], 19.5)

    def test_spectrogram_buffer_emits_only_complete_minutes_and_resets(self):
        buffer = SessionSpectrogramBuffer(sps=2)

        self.assertEqual(buffer.add_samples(np.arange(119)), [])
        completed = buffer.add_samples(np.arange(119, 240))
        self.assertEqual([minute for minute, _ in completed], [1, 2])
        np.testing.assert_array_equal(completed[0][1], np.arange(120))
        np.testing.assert_array_equal(completed[1][1], np.arange(120, 240))
        self.assertEqual(buffer.pending_count, 0)

        buffer.reset(sps=2)
        self.assertEqual(buffer.completed_minutes, 0)
        self.assertEqual(buffer.add_samples(np.arange(119)), [])
        self.assertEqual(buffer.add_samples(np.array([119]))[0][0], 1)

    def test_spectrum_windows_support_long_low_rate_intervals(self):
        samples = np.arange(600, dtype=float)
        for value, seconds in (
                ("10s", 10), ("60s", 60), ("3min", 180),
                ("5min", 300), ("10min", 600)):
            self.assertEqual(parse_interval_seconds(value), seconds)
            self.assertEqual(
                latest_samples([samples], 1, seconds).size,
                min(seconds, samples.size))

    def test_histogram_uses_the_selected_rolling_window(self):
        chunks = [np.arange(1000)]

        counts, edges = build_histogram(chunks, sps=10, duration=30)

        self.assertEqual(counts.sum(), 300)
        self.assertEqual(edges[0], 700)
        self.assertEqual(edges[-1], 999)

    def test_elapsed_time_uses_readable_units(self):
        self.assertEqual(format_elapsed(3660), "1 h 1 min")


class QuerySafetyTests(unittest.TestCase):
    def test_queries_are_rejected_during_usb_streaming_without_serial_io(self):
        usb = USBserial.__new__(USBserial)
        usb.ser = Mock(is_open=True)
        usb.streaming = True
        usb._rx_buffer = bytearray()

        with self.assertRaisesRegex(RuntimeError, "Stop USB recording"):
            usb.query_ADS("CONF:SPS?")

        usb.ser.write.assert_not_called()
        usb.ser.read.assert_not_called()

    def test_empty_buffer_stats_do_not_overwrite_selected_sample_rate(self):
        usb = USBserial.__new__(USBserial)
        usb.length = 0
        usb.sps = 10
        usb.cbuf = []
        usb.cnt = 0
        usb.l4 = Mock()
        usb.act1Button = Mock()
        usb.spsbox = Mock()

        output = StringIO()
        with redirect_stdout(output):
            for _ in range(10):
                usb.updateStats()

        usb.spsbox.set.assert_not_called()
        usb.act1Button.configure.assert_called_with(state='normal')
        self.assertEqual(output.getvalue(), '')


class PlotOptionTests(unittest.TestCase):
    def test_secondary_plot_selection_never_exceeds_two_plots(self):
        data = Data.__new__(Data)
        data.secondary_view = None
        data.spectrum_var = Mock(get=Mock(return_value=True))
        data.histogram_var = Mock(get=Mock(return_value=False))
        data._rebuildPlotAxes = Mock()
        data.timer_id = None
        data.updatePlot = Mock()

        data.toggleSecondaryView('spectrum')
        self.assertEqual(data.visiblePlotCount(), 2)
        data.spectrum_var.set.assert_called_with(True)
        data.histogram_var.set.assert_called_with(False)
        data.spectrum_var.get.return_value = False
        data.toggleSecondaryView('spectrum')
        self.assertEqual(data.visiblePlotCount(), 1)

        data.histogram_var.get.return_value = True
        data.toggleSecondaryView('histogram')
        self.assertEqual(data.visiblePlotCount(), 2)
        data.spectrum_var.set.assert_called_with(False)
        data.histogram_var.set.assert_called_with(True)

        data.setSecondaryView(None)
        self.assertEqual(data.visiblePlotCount(), 1)


if __name__ == '__main__':
    unittest.main()
