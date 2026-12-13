#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

"""Perceptual simultaneous masking in the frequency domain for InterCom (MDCT, WPT, and DWT)."""

import argparse
import atexit
from collections import deque
import logging
import multiprocessing as mp
import os
import struct
import zlib

os.environ.setdefault("PYGAME_HIDE_SUPPORT_PROMPT", "1")

import numpy as np
import pywt

import minimal
from BR_control_no import BR_Control_No
from ToH_MDCT_coding import ToH_MDCT, ToH_MDCT__verbose, threshold_of_hearing

# Both temporal_MDCT_coding and temporal_no_overlapped_DWT_coding define '-w'.
# Detach '-w' from --window (keeping '--window' intact) before importing DWT/WPT.
if "-w" in minimal.parser._option_string_actions:
    _window_action = minimal.parser._option_string_actions.pop("-w")
    if "-w" in _window_action.option_strings:
        _window_action.option_strings.remove("-w")

from temporal_overlapped_DWT_coding import (
    Temporal_Overlapped_DWT,
    Temporal_Overlapped_DWT__verbose,
)
from temporal_overlapped_WPT_coding import (
    Temporal_Overlapped_WPT,
    Temporal_Overlapped_WPT__verbose,
)


def _add_argument_safe(*args, **kwargs):
    try:
        minimal.parser.add_argument(*args, **kwargs)
    except argparse.ArgumentError:
        pass


_add_argument_safe(
    "--masking_mode",
    type=str,
    default="previous",
    choices=["previous", "current", "static"],
    help="Source for dynamic quantization steps: previous chunk (0 overhead), current chunk (transmits steps), or static ToH",
)
_add_argument_safe(
    "--masking_window",
    type=int,
    default=3,
    help="Number of adjacent chunks in the sliding window for simultaneous masking (default: 3)",
)
_add_argument_safe(
    "--transform",
    type=str,
    default="mdct",
    choices=["mdct", "wpt", "dwt"],
    help="Transform used when running simultaneous_masking.py directly (default: mdct)",
)
def hz_to_bark(frequencies_hz):
    """Map frequency in Hz to the Bark critical-band scale (Terhardt)."""
    f = np.asarray(frequencies_hz, dtype=np.float64)
    return 13.0 * np.arctan(0.00076 * f) + 3.5 * np.arctan((f / 7500.0) ** 2)


def spreading_function_db(delta_bark):
    """Schroeder spreading function in dB as a function of dz = z_maskee - z_masker."""
    x = np.asarray(delta_bark, dtype=np.float64) + 0.474
    return 15.81 + 7.5 * x - 17.5 * np.sqrt(1.0 + x * x)


def build_spreading_matrix(frequencies_hz):
    """Precompute linear spreading matrix S[b, j] = 10**(SF(z_b - z_j) / 10)."""
    z = hz_to_bark(frequencies_hz)
    sf_db = spreading_function_db(z[:, None] - z[None, :])
    return np.power(10.0, sf_db / 10.0)


def compute_band_static_toh(band_bounds_hz, points_per_band=32):
    """Compute average static Threshold of Hearing (dB SPL) per subband [f_low, f_high]."""
    values = np.empty(len(band_bounds_hz), dtype=np.float64)
    for idx, (f_low, f_high) in enumerate(band_bounds_hz):
        low = max(float(f_low), 20.0)
        high = max(float(f_high), low)
        grid = np.linspace(low, high, points_per_band)
        values[idx] = np.mean(threshold_of_hearing(grid))
    return values


def compute_dynamic_threshold(
    power_history,
    sf_matrix,
    static_toh,
    bark_widths=None,
):
    """Compute dynamic ToH (dB) combining multiple maskers via spreading and sliding window."""
    power = np.mean(power_history, axis=0)
    if bark_widths is not None:
        power = power / np.maximum(bark_widths, 1.0)
    spread_power = np.einsum("ij,j->i", sf_matrix, power)
    mask_db = 10.0 * np.log10(np.maximum(spread_power, 1e-12)) - 6.0
    return np.maximum(static_toh, mask_db)


def steps_from_threshold(dyn_toh, static_max, master_q):
    """Convert dynamic ToH (dB) and master step size into per-band quantization steps (>= 1)."""
    return np.maximum(1.0, float(master_q) + dyn_toh - float(static_max))


def _encode_steps(steps):
    """Delta-encode and DEFLATE-compress integer per-band steps for current-chunk mode."""
    steps_int = np.ceil(np.maximum(1.0, steps)).astype(np.int32)
    diffs = np.diff(steps_int, prepend=0)
    if np.all(np.abs(diffs) <= 32767):
        raw = b"\x00" + diffs.astype(np.int16).tobytes()
    else:
        raw = b"\x01" + diffs.astype(np.int32).tobytes()
    return zlib.compress(raw, level=zlib.Z_BEST_COMPRESSION)


def _decode_steps(payload):
    """Decompress and reconstruct per-band quantization steps from delta-encoded payload."""
    raw = zlib.decompress(payload)
    fmt = raw[0]
    dtype = np.int16 if fmt == 0 else np.int32
    diffs = np.frombuffer(raw[1:], dtype=dtype)
    return np.cumsum(diffs, dtype=np.int64).astype(np.float64)


def _masking_worker(in_q, out_enc, out_dec, frequencies_hz, static_toh, bark_widths, window_size):
    """Background worker process computing dynamic quantization steps via Queue IPC."""
    sf_matrix = build_spreading_matrix(frequencies_hz)
    static_max = float(np.max(static_toh))
    histories = {
        "enc": deque(maxlen=window_size),
        "dec": deque(maxlen=window_size),
    }

    out_enc.put(None)  # La matriz está lista antes de abrir el audio.
    while True:
        msg = in_q.get()
        if msg is None:
            break
        key, band_power, master_q = msg
        histories[key].append(band_power)
        dyn_toh = compute_dynamic_threshold(
            np.asarray(histories[key], dtype=np.float64),
            sf_matrix,
            static_toh,
            bark_widths=bark_widths,
        )
        steps = np.ceil(steps_from_threshold(dyn_toh, static_max, master_q))
        target_q = out_enc if key == "enc" else out_dec
        target_q.put(steps)

    # Al cerrar ya no se usarán los pasos calculados para el último bloque.
    out_enc.cancel_join_thread()
    if out_dec is not None:
        out_dec.cancel_join_thread()


class _SimultaneousMaskingMixin:
    """Shared simultaneous masking logic and multiprocessing management for InterCom codecs."""

    def data_flow_control(self):
        # El paso global debe ser el mismo en el emisor y en el receptor.
        pass

    def _init_masking(self):
        self.masking_mode = getattr(minimal.args, "masking_mode", "previous")
        self.masking_window = max(1, int(getattr(minimal.args, "masking_window", 3)))

        self.band_bounds = self._build_band_bounds()
        self.frequencies = np.array([0.5 * (a + b) for a, b in self.band_bounds], dtype=np.float64)
        self.static_toh = self._static_threshold()
        self.static_max = float(np.max(self.static_toh))
        self.bark_widths = self._compute_bark_widths()

        initial_steps = steps_from_threshold(
            self.static_toh, self.static_max, self.quantization_step_size
        )
        self.enc_steps = initial_steps.copy()
        self.dec_steps = initial_steps.copy()
        self.enc_pending = False
        self.dec_pending = False

        self.in_q = None
        self.out_enc = None
        self.out_dec = None
        self._worker_process = None
        self.worker_pid = None

        if self.masking_mode != "static":
            self.in_q = mp.Queue()
            self.out_enc = mp.Queue()
            self.out_dec = mp.Queue() if self.masking_mode == "previous" else None

            self._worker_process = mp.Process(
                target=_masking_worker,
                args=(
                    self.in_q,
                    self.out_enc,
                    self.out_dec,
                    self.frequencies,
                    self.static_toh,
                    self.bark_widths,
                    self.masking_window,
                ),
                daemon=True,
            )
            self._worker_process.start()
            self.worker_pid = self._worker_process.pid
            atexit.register(self.close)
            self.out_enc.get(timeout=15)

        logging.info(
            f"Simultaneous masking: mode={self.masking_mode}, window={self.masking_window}, "
            f"subbands={len(self.frequencies)}, worker_pid={self.worker_pid}"
        )

    def _static_threshold(self):
        return compute_band_static_toh(self.band_bounds)

    def _compute_bark_widths(self):
        return None

    def close(self):
        """Stop the worker process and release its queues."""
        if self._worker_process is None:
            return

        atexit.unregister(self.close)
        self.in_q.put(None)
        self._worker_process.join(timeout=1.0)
        if self._worker_process.is_alive():
            self._worker_process.terminate()
            self._worker_process.join()
        self._worker_process.close()
        self._worker_process = None
        for work_queue in (self.in_q, self.out_enc, self.out_dec):
            if work_queue is not None:
                work_queue.cancel_join_thread()
                work_queue.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def band_steps(self):
        """Return the current encoder quantization step size per subband."""
        return self.enc_steps

    def pack(self, chunk_number, chunk):
        """Analyze, compute/apply dynamic quantization steps, and entropy-pack chunk."""
        analyzed = self.analyze(chunk)

        if self.masking_mode == "current":
            power = self._subband_power(analyzed)
            self.in_q.put(("enc", power, self.quantization_step_size))
            self.enc_steps = self.out_enc.get()
        elif self.enc_pending:
            # Ambos extremos esperan los pasos del mismo bloque.
            self.enc_steps = self.out_enc.get()

        quantized = self._quantize_subbands(analyzed, self.enc_steps)
        if self.masking_mode == "previous":
            dequantized = self._dequantize_subbands(quantized, self.enc_steps)
            self.in_q.put(("enc", self._subband_power(dequantized), self.quantization_step_size))
            self.enc_pending = True

        payload = super(BR_Control_No, self).pack(chunk_number, quantized)
        if self.masking_mode == "current":
            meta = _encode_steps(self.enc_steps)
            payload = struct.pack("!H", len(meta)) + meta + payload
        return payload

    def unpack(self, packed_chunk):
        """Recover the steps, dequantize and synthesize the chunk."""
        if self.masking_mode == "current":
            (meta_len,) = struct.unpack("!H", packed_chunk[:2])
            self.dec_steps = _decode_steps(packed_chunk[2 : 2 + meta_len])
            packed_chunk = packed_chunk[2 + meta_len :]
        elif self.dec_pending:
            self.dec_steps = self.out_dec.get()

        chunk_number, quantized = super(BR_Control_No, self).unpack(packed_chunk)
        dequantized = self._dequantize_subbands(quantized, self.dec_steps)
        if self.masking_mode == "previous":
            self.in_q.put(("dec", self._subband_power(dequantized), self.quantization_step_size))
            self.dec_pending = True

        return chunk_number, self.synthesize(dequantized)


class Simultaneous_Masking_MDCT(_SimultaneousMaskingMixin, ToH_MDCT):
    """Simultaneous masking InterCom layer using overlapped MDCT (uniform subbands)."""

    def __init__(self):
        ToH_MDCT.__init__(self)
        self._init_masking()

    def _build_band_bounds(self):
        bw = minimal.args.frames_per_second / (2.0 * self.N)
        return [(b * bw, (b + 1) * bw) for b in range(self.N)]

    def _static_threshold(self):
        return threshold_of_hearing(self.frequencies)

    def _quantize_subbands(self, analyzed, steps):
        return (analyzed / steps[:, None]).astype(np.int32)

    def _dequantize_subbands(self, quantized, steps):
        return quantized * steps[:, None]

    def _subband_power(self, coeffs):
        norm = 2.0 * self.N if coeffs.shape[1] == 2 else float(self.N)
        return np.mean(coeffs.astype(np.float64) ** 2, axis=1) / norm


class Simultaneous_Masking_MDCT__verbose(Simultaneous_Masking_MDCT, ToH_MDCT__verbose):
    pass


def _clamp_wavelet_levels():
    """Ensure wavelet overlap never exceeds frames_per_chunk when testing small chunks."""
    wav = pywt.Wavelet(minimal.args.wavelet_name)
    max_len = max(wav.dec_len, wav.rec_len)
    levels = int(minimal.args.levels) if minimal.args.levels else 4
    while levels > 1 and max_len * (1 << levels) > minimal.args.frames_per_chunk:
        levels -= 1
    minimal.args.levels = str(levels)


class Simultaneous_Masking_WPT(_SimultaneousMaskingMixin, Temporal_Overlapped_WPT):
    """Simultaneous masking InterCom layer using overlapped WPT (uniform subbands)."""

    def __init__(self):
        _clamp_wavelet_levels()
        Temporal_Overlapped_WPT.__init__(self)
        self._init_masking()

    def _build_band_bounds(self):
        bw = (minimal.args.frames_per_second / 2.0) / self.number_of_subbands
        return [(b * bw, (b + 1) * bw) for b in range(self.number_of_subbands)]

    def _quantize_subbands(self, analyzed, steps):
        per_coef = np.repeat(steps, self.subbands_length)[:, None]
        return (analyzed / per_coef).astype(np.int32)

    def _dequantize_subbands(self, quantized, steps):
        per_coef = np.repeat(steps, self.subbands_length)[:, None]
        return quantized * per_coef

    def _subband_power(self, coeffs):
        fpc = minimal.args.frames_per_chunk
        ch = coeffs.shape[1]
        norm = 2.0 * fpc if ch == 2 else float(fpc)
        bands = coeffs.reshape(self.number_of_subbands, self.subbands_length, ch).astype(np.float64)
        return np.sum(np.mean(bands ** 2, axis=2), axis=1) / norm


class Simultaneous_Masking_WPT__verbose(
    Simultaneous_Masking_WPT, Temporal_Overlapped_WPT__verbose
):
    pass


class Simultaneous_Masking_DWT(_SimultaneousMaskingMixin, Temporal_Overlapped_DWT):
    """Simultaneous masking InterCom layer using overlapped DWT (dyadic subbands)."""

    def __init__(self):
        _clamp_wavelet_levels()
        Temporal_Overlapped_DWT.__init__(self)
        self.band_slices = [self.slices[0][0]] + [
            self.slices[i + 1]["d"][0] for i in range(self.DWT_levels)
        ]
        self._init_masking()

    def _build_band_bounds(self):
        nyq = minimal.args.frames_per_second / 2.0
        L = self.DWT_levels
        bounds = [(0.0, nyq / (2**L))]
        for i in range(1, L + 1):
            bounds.append((nyq / (2 ** (L - i + 1)), nyq / (2 ** (L - i))))
        return bounds

    def _compute_bark_widths(self):
        widths = [
            max(1.0, float(hz_to_bark(b) - hz_to_bark(max(a, 20.0))))
            for a, b in self.band_bounds
        ]
        return np.array(widths, dtype=np.float64)

    def _quantize_subbands(self, analyzed, steps):
        out = np.empty_like(analyzed, dtype=np.int32)
        for sl, step in zip(self.band_slices, steps):
            out[sl] = (analyzed[sl] / step).astype(np.int32)
        return out

    def _dequantize_subbands(self, quantized, steps):
        out = np.empty_like(quantized, dtype=np.float64)
        for sl, step in zip(self.band_slices, steps):
            out[sl] = quantized[sl] * step
        return out

    def _subband_power(self, coeffs):
        fpc = minimal.args.frames_per_chunk
        norm = 2.0 * fpc if coeffs.shape[1] == 2 else float(fpc)
        return np.array(
            [
                np.sum(np.mean(coeffs[sl].astype(np.float64) ** 2, axis=1)) / norm
                for sl in self.band_slices
            ],
            dtype=np.float64,
        )


class Simultaneous_Masking_DWT__verbose(
    Simultaneous_Masking_DWT, Temporal_Overlapped_DWT__verbose
):
    pass


# Default InterCom layer alias
Simultaneous_Masking = Simultaneous_Masking_MDCT
Simultaneous_Masking__verbose = Simultaneous_Masking_MDCT__verbose


if __name__ == "__main__":
    minimal.parser.description = __doc__
    try:
        import argcomplete
    except ImportError:
        pass
    else:
        argcomplete.autocomplete(minimal.parser)

    minimal.args = minimal.parser.parse_known_args()[0]
    verbose = (
        minimal.args.show_stats
        or minimal.args.show_samples
        or minimal.args.show_spectrum
    )

    transform_map = {
        "mdct": (Simultaneous_Masking_MDCT, Simultaneous_Masking_MDCT__verbose),
        "wpt": (Simultaneous_Masking_WPT, Simultaneous_Masking_WPT__verbose),
        "dwt": (Simultaneous_Masking_DWT, Simultaneous_Masking_DWT__verbose),
    }
    cls_std, cls_verb = transform_map[minimal.args.transform]
    intercom = cls_verb() if verbose else cls_std()

    try:
        intercom.run()
    except KeyboardInterrupt:
        minimal.parser.exit("\nSIGINT received.")
    finally:
        intercom.close()
        intercom.print_final_averages()
