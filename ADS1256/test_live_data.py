import struct
import os
import tempfile
import unittest
import datetime as dt
from contextlib import redirect_stdout
from io import StringIO
from unittest.mock import Mock, patch

import numpy as np
from matplotlib.figure import Figure

from main import (
    Data,
    SPECTROGRAM_CMAP,
    SessionSpectrogramRows,
    USBserial,
    VOLTAGE_RANGE_MAP,
    apply_lowpass_filter,
    build_histogram,
    build_rolling_trace,
    calculate_spectrogram,
    calculate_spectrum,
    design_lowpass_filter,
    extract_complete_frames,
    format_elapsed,
    histogram_stats_due,
    latest_samples,
    next_minute_boundary,
    parse_interval_seconds,
    SessionSpectrogramBuffer,
    unique_output_path,
)
from recording import (
    BinaryRecordingWriter,
    SPS_2_5_SENTINEL,
    decode_sps,
    encode_sps,
)


class MockSelector:
    def __init__(self, values, selected):
        self.values = list(values)
        self.selected = selected

    def get(self):
        return self.selected

    def set(self, value):
        self.selected = value

    def __getitem__(self, key):
        if key == 'values':
            return self.values
        raise KeyError(key)


class ReceiveBufferTests(unittest.TestCase):
    def test_ffff_sps_sentinel_decodes_as_2_5(self):
        header = struct.pack(
            '<HHIBBH', 2, SPS_2_5_SENTINEL, 1234, 1, 1, 0)
        payload = np.array([1, -2], dtype='<i4').tobytes()

        frames = extract_complete_frames(bytearray(header + payload))

        self.assertEqual(len(frames), 1)
        self.assertEqual(frames[0][0][1], 2.5)
        np.testing.assert_array_equal(frames[0][1], [1, -2])
        self.assertEqual(decode_sps(SPS_2_5_SENTINEL), 2.5)
        self.assertEqual(encode_sps(2.5), SPS_2_5_SENTINEL)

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

    def test_interleaved_multichannel_payload_is_split_by_sample(self):
        for channels in (2, 4):
            with self.subTest(channels=channels):
                header = struct.pack(
                    '<HHIBBH', 2, 100, 1234, 1, channels, 0)
                expected = np.arange(
                    2 * channels, dtype='<i4').reshape(2, channels)
                payload = expected.tobytes()
                frames = extract_complete_frames(
                    bytearray(header + payload))

                self.assertEqual(len(frames), 1)
                np.testing.assert_array_equal(frames[0][1], expected)

    def test_distinct_channel_signals_remain_distinct_in_traces(self):
        expected = np.array([
            [0, 100, -100, 1000],
            [1, 101, -99, 1001],
            [0, 100, -100, 1000],
            [-1, 99, -101, 999],
        ], dtype='<i4')
        header = struct.pack('<HHIBBH', 4, 50, 1234, 1, 4, 0)
        frames = extract_complete_frames(
            bytearray(header + expected.tobytes()))

        self.assertEqual(len(frames), 1)
        samples = frames[0][1]
        self.assertEqual(samples.shape, (4, 4))
        for channel in range(4):
            _, trace = build_rolling_trace(
                [samples], sps=1, duration=4, max_points=4,
                channel=channel)
            np.testing.assert_array_equal(trace, expected[:, channel])


class BinaryRecordingTests(unittest.TestCase):
    def test_writer_encodes_2_5_sps_sentinel_and_metadata(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, 'capture_2_5.bin')
            header = (2, 2.5, 1796132427, 2, 1, 0)
            writer = BinaryRecordingWriter(path)
            writer.write_frame(header, np.array([10, 11], dtype='<i4'))
            writer.close()

            with open(path, 'rb') as binary:
                raw_header = struct.unpack(
                    '<HHIBBH', binary.read(12))
            self.assertEqual(
                raw_header,
                (2, SPS_2_5_SENTINEL, 1796132427, 2, 1, 0))

            with open(os.path.splitext(path)[0] + '.txt', 'r') as log:
                metadata = dict(
                    line.rstrip().split('=', 1) for line in log)
            self.assertEqual(metadata['sps'], '2.5')

    def test_writer_round_trips_supported_channel_counts_and_metadata(self):
        with tempfile.TemporaryDirectory() as directory:
            for channels in (1, 2, 4):
                path = os.path.join(directory, f"capture_{channels}.bin")
                length = 2
                header = (length, 50, 1796132427, 2, channels, 0)
                values = np.arange(
                    length * channels, dtype='<i4') + 10
                writer = BinaryRecordingWriter(path)
                writer.write_frame(header, values)
                writer.close()

                with open(path, 'rb') as binary:
                    saved_header = binary.read(12)
                    saved_values = np.frombuffer(
                        binary.read(), dtype='<i4')
                self.assertEqual(
                    struct.unpack('<HHIBBH', saved_header), header)
                np.testing.assert_array_equal(saved_values, values)
                self.assertEqual(
                    os.path.getsize(path), 12 + length * channels * 4)

                with open(os.path.splitext(path)[0] + '.txt', 'r') as log:
                    metadata = dict(
                        line.rstrip().split('=', 1) for line in log)
                self.assertEqual(metadata['start_day'], '2026-12-01')
                self.assertEqual(metadata['start_time'], '13:40:00')
                self.assertEqual(metadata['epochtime'], '1796132427')
                self.assertEqual(metadata['sps'], '50')
                self.assertEqual(metadata['channels'], str(channels))
                for channel in range(1, channels + 1):
                    self.assertEqual(metadata[f'ch{channel}_gain'], '2')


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

    def test_latest_samples_preserves_interleaved_channel_alignment(self):
        chunks = [
            np.array([[0, 100], [1, 101]]),
            np.array([[2, 102], [3, 103]])]

        samples = latest_samples(chunks, sps=2, duration=2, channel=None)

        np.testing.assert_array_equal(
            samples, [[0, 100], [1, 101], [2, 102], [3, 103]])
        _, second_channel = build_rolling_trace(
            chunks, sps=2, duration=2, channel=1, max_points=4)
        np.testing.assert_array_equal(second_channel, [100, 101, 102, 103])

    def test_sixty_second_spectrum_uses_sixty_seconds_of_samples(self):
        samples = np.arange(300, dtype=float)
        spectrum_window = latest_samples([samples], sps=5, duration=60)

        self.assertEqual(spectrum_window.size, 300)
        frequencies, _ = calculate_spectrum(spectrum_window, sps=5)
        self.assertAlmostEqual(frequencies[1] - frequencies[0], 1 / 60)

    def test_spectrogram_uses_overlapping_twenty_second_fft_windows(self):
        samples = np.sin(np.arange(30 * 100) * (2 * np.pi * 5 / 100))

        times, frequencies, magnitude = calculate_spectrogram(samples, sps=100)

        self.assertEqual(magnitude.shape[1], 2)
        self.assertLessEqual(magnitude.shape[0], 512)
        self.assertGreater(frequencies[-1], 0)
        self.assertAlmostEqual(frequencies[1] - frequencies[0], 0.05)
        np.testing.assert_allclose(times, [10, 20])

    def test_spectrogram_buffer_emits_after_warmup_then_every_ten_seconds(self):
        buffer = SessionSpectrogramBuffer(sps=2)

        self.assertEqual(buffer.add_samples(np.arange(39)), [])
        first = buffer.add_samples(np.array([39]))
        self.assertEqual([row for row, _ in first], [1])
        np.testing.assert_array_equal(first[0][1], np.arange(40))
        second = buffer.add_samples(np.arange(40, 60))
        self.assertEqual([row for row, _ in second], [2])
        np.testing.assert_array_equal(second[0][1], np.arange(20, 60))
        self.assertEqual(buffer.pending_count, 20)

        buffer.reset(sps=2)
        self.assertEqual(buffer.completed_windows, 0)
        self.assertEqual(buffer.add_samples(np.arange(39)), [])
        self.assertEqual(buffer.add_samples(np.array([39]))[0][0], 1)

    def test_session_spectrogram_spools_all_rows_and_bounds_rendered_grid(self):
        rows = SessionSpectrogramRows()
        try:
            for value in range(10):
                rows.append(np.full(4, value))
            self.assertEqual(len(rows), 10)
            rendered = rows.plot_rows(max_rows=3)
            self.assertEqual(rendered.shape, (3, 4))
            np.testing.assert_allclose(rendered[:, 0], [1.5, 5.5, 8.5])
        finally:
            rows.close()

    def test_spectrogram_session_reset_discards_old_spooled_rows(self):
        data = Data.__new__(Data)
        data.channel_count = 1
        data._session_rows = [SessionSpectrogramRows()]
        data._session_rows[0].append(np.array([1.0, 2.0]))

        data._resetSessionRows()

        self.assertEqual(len(data._session_rows), 1)
        self.assertEqual(len(data._session_rows[0]), 0)
        for rows in data._session_rows:
            rows.close()
        self.assertEqual(SPECTROGRAM_CMAP, "viridis")

    def test_spectrum_windows_support_long_low_rate_intervals(self):
        samples = np.arange(600, dtype=float)
        for value, seconds in (
                ("10s", 10), ("30s", 30), ("60s", 60), ("3min", 180),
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
    def test_set_command_sends_selected_voltage_range(self):
        usb = USBserial.__new__(USBserial)
        usb.streaming = False
        usb.channel_map = {1: "1", 2: "2", 4: "4"}
        usb.frequency_map = {50: "50Hz"}
        usb.range_map = VOLTAGE_RANGE_MAP
        usb.channelbox = MockSelector(["1", "2", "4"], "4")
        usb.spsbox = MockSelector(["50Hz"], "50Hz")
        selected_range = VOLTAGE_RANGE_MAP[312]
        usb.rangebox = MockSelector(
            list(VOLTAGE_RANGE_MAP.values()), selected_range)
        usb.command_ADS = Mock()
        usb.query_ADS = Mock()

        with patch('main.time.sleep'):
            usb.set_command()

        self.assertEqual(
            [call.args[0] for call in usb.command_ADS.call_args_list],
            ["CONF:CHAN 4", "CONF:SPS 50", "CONF:RANGE 312"])
        usb.query_ADS.assert_not_called()
        self.assertEqual(usb.range_mv, 312)
        self.assertEqual(usb.sps, 50)

    def test_set_command_does_not_read_back_2_5_hz_sample_rate(self):
        usb = USBserial.__new__(USBserial)
        usb.streaming = False
        usb.channel_map = {1: "1"}
        usb.frequency_map = {2: "2.5Hz"}
        usb.range_map = VOLTAGE_RANGE_MAP
        usb.channelbox = MockSelector(["1"], "1")
        usb.spsbox = MockSelector(["2.5Hz"], "2.5Hz")
        usb.rangebox = MockSelector(
            list(VOLTAGE_RANGE_MAP.values()), VOLTAGE_RANGE_MAP[5000])
        usb.command_ADS = Mock()
        usb.query_ADS = Mock()

        with patch('main.time.sleep'):
            usb.set_command()

        self.assertEqual(
            [call.args[0] for call in usb.command_ADS.call_args_list],
            ["CONF:CHAN 1", "CONF:SPS 2", "CONF:RANGE 5000"])
        usb.query_ADS.assert_not_called()
        self.assertEqual(usb.sps, 2.5)
        self.assertEqual(usb.spsbox.get(), "2.5Hz")

    def test_get_command_queries_and_displays_all_settings(self):
        usb = USBserial.__new__(USBserial)
        usb.range_map = VOLTAGE_RANGE_MAP
        usb.frequency_map = {2: "2.5Hz", 50: "50Hz"}
        usb.channel_map = {1: "1", 2: "2", 4: "4"}
        usb.query_ADS = Mock(side_effect=[b"4", b"2.5", b"2500"])
        usb.channelbox = Mock()
        usb.spsbox = Mock()
        usb.rangebox = Mock()
        usb.msg = Mock()

        usb.get_command()

        self.assertEqual(
            [call.args[0] for call in usb.query_ADS.call_args_list],
            ["CONF:CHAN?", "CONF:SPS?", "CONF:RANGE?"])
        self.assertEqual(usb.sps, 2.5)
        usb.spsbox.set.assert_called_once_with("2.5Hz")
        self.assertEqual(usb.range_mv, 2500)
        usb.rangebox.set.assert_called_once_with(VOLTAGE_RANGE_MAP[2500])
        usb.msg.assert_not_called()

    def test_init_ui_exposes_exact_voltage_ranges_as_read_only_selector(self):
        usb = USBserial.__new__(USBserial)
        usb.window = Mock()
        usb._updateStartButtonState = Mock()
        usb.get_command = Mock()

        with patch('main.tk.LabelFrame'), patch('main.tk.Label'), \
                patch('main.tk.Checkbutton'), patch('main.tk.Button'), \
                patch('main.tk.IntVar'), \
                patch('main.ttk.Combobox') as combo_constructor:
            usb.initUI()

        self.assertEqual(
            combo_constructor.call_args_list[-1].kwargs['values'],
            list(VOLTAGE_RANGE_MAP.values()))
        self.assertEqual(
            combo_constructor.call_args_list[-1].kwargs['state'], 'readonly')
        usb.rangebox.set.assert_called_once_with(VOLTAGE_RANGE_MAP[5000])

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
        usb.ser = Mock(is_open=True)
        usb.check1var = Mock(get=Mock(return_value=1))
        usb.check2var = Mock(get=Mock(return_value=0))

        output = StringIO()
        with redirect_stdout(output):
            for _ in range(10):
                usb.updateStats()

        usb.spsbox.set.assert_not_called()
        usb.act1Button.configure.assert_called_with(state='normal')
        self.assertEqual(output.getvalue(), '')

    def test_start_recording_requires_at_least_one_selected_destination(self):
        usb = USBserial.__new__(USBserial)
        usb.ser = Mock(is_open=True)
        usb.act1Button = Mock()
        usb.check1var = Mock(get=Mock(return_value=0))
        usb.check2var = Mock(get=Mock(return_value=0))

        usb._updateStartButtonState()
        usb.act1Button.configure.assert_called_with(state='disabled')

        usb.check2var.get.return_value = 1
        usb._updateStartButtonState()
        usb.act1Button.configure.assert_called_with(state='normal')

        usb.check2var.get.return_value = 0
        usb._updateStartButtonState()
        usb.act1Button.configure.assert_called_with(state='disabled')


class PlotEnhancementTests(unittest.TestCase):
    def test_elliptic_lowpass_filter_is_sos_stable_and_rejects_bad_nyquist(self):
        sos = design_lowpass_filter(1000, 25.0)
        self.assertEqual(sos.shape, (3, 6))
        self.assertTrue(np.all(np.isfinite(sos)))
        with self.assertRaisesRegex(ValueError, "below Nyquist"):
            design_lowpass_filter(40, 25.0)

        t = np.arange(1000) / 1000
        mixed = np.sin(2 * np.pi * 5 * t) + np.sin(2 * np.pi * 100 * t)
        filtered = apply_lowpass_filter(mixed, 1000, 25.0)
        self.assertLess(np.std(filtered[200:]), np.std(mixed[200:]))

    def test_save_schedule_targets_next_utc_minute_and_names_are_unique(self):
        now = dt.datetime(
            2026, 12, 1, 12, 34, 12, 250000,
            tzinfo=dt.timezone.utc)
        delay, boundary = next_minute_boundary(now)
        self.assertEqual(boundary.minute, 35)
        self.assertEqual(boundary.second, 0)
        self.assertAlmostEqual(delay, 47.75)

        with tempfile.TemporaryDirectory() as directory:
            path = unique_output_path(directory, "spectrum_UTC.png")
            with open(path, 'wb'):
                pass
            next_path = unique_output_path(directory, "spectrum_UTC.png")
            self.assertEqual(os.path.basename(next_path), "spectrum_UTC_001.png")

    def test_histogram_statistics_are_scheduled_occasionally(self):
        self.assertTrue(histogram_stats_due(10.0, None))
        self.assertFalse(histogram_stats_due(14.9, 10.0))
        self.assertTrue(histogram_stats_due(15.0, 10.0))

    def test_histogram_legend_uses_cached_mean_and_standard_deviation(self):
        data = Data.__new__(Data)
        data.secondary_view = 'histogram'
        data.spectrum_ax = Figure().add_subplot(111)
        data._histogram_stats = None
        data._histogram_stats_at = None
        data.canvas = Mock()
        counts, edges = np.histogram([1, 2, 3])

        data._applyHistogram((counts, edges, (2.0, 1.0)), 10)
        legend_text = data.spectrum_ax.get_legend().get_texts()[0].get_text()
        self.assertIn("mu = 2", legend_text)
        self.assertIn("sigma = 1", legend_text)

        data._applyHistogram((counts, edges, None), 10)
        self.assertEqual(data._histogram_stats, (2.0, 1.0))


class PlotOptionTests(unittest.TestCase):
    def test_timeseries_legend_is_fixed_at_upper_left(self):
        data = Data.__new__(Data)
        data.fig = Figure()
        data.canvas = None
        data.secondary_view = None
        data.channel_count = 4

        data._rebuildPlotAxes()

        self.assertEqual(data.ax.get_legend()._loc, 2)

    def test_spectrum_overlay_keeps_each_channel_labeled_and_colored(self):
        data = Data.__new__(Data)
        data.secondary_view = 'spectrum'
        data.spectrum_ax = Figure().add_subplot(111)
        data.canvas = Mock()
        data._save_after_spectrum = None
        magnitude = np.array([-20.0, -30.0])

        data._applySpectrum(
            [(np.array([0.0, 1.0]), magnitude),
             (np.array([0.0, 1.0]), magnitude - 5)],
            sps=2, duration=10)

        lines = data.spectrum_ax.get_lines()
        self.assertEqual([line.get_label() for line in lines], ['X', 'Y'])
        self.assertEqual([line.get_color() for line in lines], ['red', 'blue'])
        self.assertEqual(data.spectrum_ax.get_legend()._loc, 2)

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
