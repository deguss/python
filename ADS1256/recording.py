import datetime as dt
import os
import struct

import numpy as np


FIXED_FORMAT_STR = '<HHIBBH'
HEADER = struct.Struct(FIXED_FORMAT_STR)
LEAP_SECOND_ADJUSTMENT = 27


class BinaryRecordingWriter:
    """Write incoming frames in the STM32 binary format and a text sidecar."""

    def __init__(self, path):
        self.path = path
        self.log_path = os.path.splitext(path)[0] + '.txt'
        self._binary = open(path, 'wb')
        self._log = None

    def write_frame(self, header, samples):
        length, sps, epochtime, gain, channels, reserved = header
        values = np.asarray(samples, dtype='<i4').reshape(-1)
        if values.size != length * channels:
            raise ValueError(
                f"Frame has {values.size} values; expected "
                f"{length * channels}")
        if self._log is None:
            self._write_metadata(
                sps, epochtime, gain, channels)
        self._binary.write(HEADER.pack(*header))
        self._binary.write(values.tobytes())

    def _write_metadata(self, sps, epochtime, gain, channels):
        start = dt.datetime.fromtimestamp(
            epochtime - LEAP_SECOND_ADJUSTMENT, dt.timezone.utc)
        with open(self.log_path, 'w', encoding='utf-8', newline='\n') as log:
            log.write(f"start_day={start:%Y-%m-%d}\n")
            log.write(f"start_time={start:%H:%M:%S}\n")
            log.write(f"epochtime={epochtime}\n")
            log.write(f"sps={sps}\n")
            log.write(f"channels={channels}\n")
            for channel in range(1, channels + 1):
                log.write(f"ch{channel}_gain={gain}\n")
        self._log = True

    def close(self):
        self._binary.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
