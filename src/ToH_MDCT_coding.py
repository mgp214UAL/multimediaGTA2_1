#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

"""Adapting the MDCT quantization step sizes (QSSs) to the Threshold of Hearing (ToH)."""

import numpy as np
import logging
import math
import minimal
from temporal_MDCT_coding import Temporal_MDCT, Temporal_MDCT__verbose


class ToH_MDCT(Temporal_MDCT):

    def __init__(self):
        super().__init__()
        logging.info(__doc__)

        self.Nyquist_frequency = minimal.args.frames_per_second / 2.0
        self.subband_bandwidth = self.Nyquist_frequency / self.N
        # Center frequency (Hz) of each MDCT subband k in [0, N - 1]
        self.frequencies = (np.arange(self.N, dtype=np.float64) + 0.5) * self.subband_bandwidth

        # Evaluate ToH model T(f_k) [dB] at each MDCT subband center frequency
        self.ToH_SPLs = np.array([self.ToH_model(f) for f in self.frequencies], dtype=np.float64)

        # Shift the entire curve downward so its maximum is 0 dB.
        # Thus, when master QSS (Delta) == 1, Delta_k = max(1, 1 + shifted_ToH) == 1 for all k.
        self.shifted_ToH_SPLs = self.ToH_SPLs - np.max(self.ToH_SPLs)

        self._last_master_qss = None
        self.QSSs = np.ones(self.N, dtype=np.float64)
        self.coef_QSSs = np.ones((self.N, minimal.args.number_of_channels), dtype=np.float64)
        self.update_QSSs()

    def ToH_model(self, f):
        """Threshold of Human Hearing (ToH) model in dB SPL for frequency f (in Hz)."""
        f_khz = f / 1000.0
        return 3.64 * (f_khz ** -0.8) - 6.5 * math.exp(-0.6 * ((f_khz - 3.3) ** 2)) + 1e-3 * (f_khz ** 4)

    def linear_ToH_model(self, f):
        """Maximum allowed noise power P_k = 10^(T(f)/10) in linear scale."""
        return 10.0 ** (self.ToH_model(f) / 10.0)

    def update_QSSs(self):
        """Recompute per-subband QSSs from the current master quantization_step_size."""
        master_qss = self.quantization_step_size
        if master_qss != self._last_master_qss:
            qsss = np.maximum(1.0, self.shifted_ToH_SPLs + master_qss)
            coef_qsss = np.tile(qsss[:, None], (1, minimal.args.number_of_channels))
            self.QSSs = qsss
            self.coef_QSSs = coef_qsss
            self._last_master_qss = master_qss

    def quantize(self, chunk):
        """Deadzone quantizer using a ToH-adapted QSS per MDCT subband."""
        self.update_QSSs()
        quantized_chunk = (chunk / self.coef_QSSs).astype(np.int32)
        return quantized_chunk

    def dequantize(self, quantized_chunk):
        """Deadzone dequantizer using a ToH-adapted QSS per MDCT subband."""
        self.update_QSSs()
        chunk = quantized_chunk * self.coef_QSSs
        return chunk


class ToH_MDCT__verbose(ToH_MDCT, Temporal_MDCT__verbose):

    def __init__(self):
        super().__init__()
        self.print_QSSs()

    def print_QSSs(self, num_samples=32):
        """Print a concise summary of the per-subband QSS profile."""
        self.update_QSSs()
        indices = np.linspace(0, self.N - 1, min(num_samples, self.N), dtype=int)
        min_val = np.min(self.QSSs)
        max_val = np.max(self.QSSs)
        print(
            f"Master QSS (Delta) = {self.quantization_step_size} | "
            f"Subbands > 1: {int(np.sum(self.QSSs > 1.0))}/{self.N} | "
            f"min(Delta_k) = {min_val:.2f}, max(Delta_k) = {max_val:.2f}"
        )
        for idx in indices:
            freq = self.frequencies[idx]
            val = self.QSSs[idx]
            norm = (val - min_val) / (max_val - min_val) if max_val != min_val else 0.0
            num_stars = int(norm * 60)
            print(f"{idx + 1:4d} | {freq:7.1f} Hz | {val:7.2f} | {'*' * (num_stars + 1)}")


try:
    import argcomplete
except ImportError:
    logging.warning("argcomplete not available.")

if __name__ == "__main__":
    minimal.parser.description = __doc__

    try:
        argcomplete.autocomplete(minimal.parser)
    except Exception:
        logging.warning("argcomplete not working.")

    minimal.args = minimal.parser.parse_known_args()[0]
    if minimal.args.show_stats or minimal.args.show_samples or minimal.args.show_spectrum:
        intercom = ToH_MDCT__verbose()
    else:
        intercom = ToH_MDCT()

    try:
        intercom.run()
    except KeyboardInterrupt:
        minimal.parser.exit("\nSIGINT received.")
    finally:
        intercom.print_final_averages()
