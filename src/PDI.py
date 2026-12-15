#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

"""Capa de InterCom que calcula y muestra el PDI (Perceptual Distortion Index) por canal."""

from collections import deque
import logging
import queue
import threading

import numpy as np

import minimal
from simultaneous_masking import (
    Simultaneous_Masking,
    Simultaneous_Masking__verbose,
    build_spreading_matrix,
)
from ToH_MDCT_coding import threshold_of_hearing


class PerceptualDistortionModel:
    """Calcula el PDI por canal en el dominio MDCT usando el ToH dinámico de la señal original."""

    def __init__(
        self,
        sample_rate,
        chunk_size,
        mdct_matrix=None,
        window=None,
        masking_window=3,
        use_dynamic_toh=True,
    ):
        self.sample_rate = float(sample_rate)
        self.chunk_size = int(chunk_size)
        self.masking_window = max(1, int(masking_window))
        self.use_dynamic_toh = bool(use_dynamic_toh)

        n = np.arange(2 * self.chunk_size, dtype=np.float64)
        if mdct_matrix is None:
            k = np.arange(self.chunk_size, dtype=np.float64)[:, None]
            self.mdct_matrix = (
                np.cos((np.pi / self.chunk_size) * (n + 0.5 + self.chunk_size / 2.0) * (k + 0.5))
                * np.sqrt(2.0 / self.chunk_size)
            )
        else:
            self.mdct_matrix = np.asarray(mdct_matrix, dtype=np.float64)

        if window is None:
            self.window = np.sin((np.pi / (2.0 * self.chunk_size)) * (n + 0.5))
        else:
            self.window = np.asarray(window, dtype=np.float64)

        band_width = self.sample_rate / (2.0 * self.chunk_size)
        self.frequencies = (np.arange(self.chunk_size, dtype=np.float64) + 0.5) * band_width
        self.static_toh = threshold_of_hearing(self.frequencies)
        self.sf_matrix = build_spreading_matrix(self.frequencies) if self.use_dynamic_toh else None

        self.reset()

    def reset(self):
        """Reinicia los búferes internos de solapamiento MDCT y la ventana de enmascaramiento."""
        self._prev_ref = None
        self._prev_test = None
        self._power_history = deque(maxlen=self.masking_window)

    def _mdct_step(self, chunk, prev_chunk):
        block_2n = np.vstack((prev_chunk, chunk))
        return self.mdct_matrix @ (block_2n * self.window[:, None])

    def _threshold_power(self, ref_coeffs):
        if not self.use_dynamic_toh:
            return np.power(10.0, self.static_toh[:, None] / 10.0)

        # Potencia por subbanda y canal con la misma normalización que Simultaneous_Masking_MDCT.
        subband_power = (ref_coeffs ** 2) / float(self.chunk_size)
        self._power_history.append(subband_power)
        mean_power = np.mean(self._power_history, axis=0)
        spread_power = self.sf_matrix @ mean_power
        mask_db = 10.0 * np.log10(np.maximum(spread_power, 1e-12)) - 6.0
        dyn_toh_db = np.maximum(self.static_toh[:, None], mask_db)
        return np.power(10.0, dyn_toh_db / 10.0)

    def compute_chunk_pdi(self, reference_chunk, test_chunk):
        """Calcula el PDI del bloque reproducido respecto al original (un valor por canal)."""
        ref = np.asarray(reference_chunk, dtype=np.float64)
        test = np.asarray(test_chunk, dtype=np.float64)
        mono = ref.ndim == 1
        if mono:
            ref = ref[:, None]
            test = test[:, None]

        if self._prev_ref is None or self._prev_ref.shape != ref.shape:
            self._prev_ref = np.zeros_like(ref)
            self._prev_test = np.zeros_like(test)

        ref_sub = self._mdct_step(ref, self._prev_ref)
        test_sub = self._mdct_step(test, self._prev_test)
        self._prev_ref = ref.copy()
        self._prev_test = test.copy()

        error_sq = (ref_sub - test_sub) ** 2
        p_k = self._threshold_power(ref_sub)

        audible_ratio = np.where(error_sq > p_k, error_sq / p_k, 0.0)
        pdi = np.sum(audible_ratio, axis=0) / float(self.chunk_size)
        return float(pdi[0]) if mono else pdi


class PDI(Simultaneous_Masking):
    pass


class PDI__verbose(PDI, Simultaneous_Masking__verbose):
    def __init__(self):
        super().__init__()
        num_channels = minimal.args.number_of_channels
        self.pdi_model = PerceptualDistortionModel(
            sample_rate=minimal.args.frames_per_second,
            chunk_size=minimal.args.frames_per_chunk,
            mdct_matrix=self.mdct_matrix,
            window=self.window,
            masking_window=self.masking_window,
            use_dynamic_toh=(self.masking_mode != "static"),
        )

        self.average_PDI = np.zeros(num_channels, dtype=np.float64)
        self.accumulated_PDI_per_cycle = np.zeros(num_channels, dtype=np.float64)
        self.average_PDI_per_cycle = np.zeros(num_channels, dtype=np.float64)
        self._pdi_chunks_per_cycle = 0
        self._pdi_cycles = 0

        self._pdi_lock = threading.Lock()
        self._pdi_queue = queue.Queue()
        self._pdi_closed = False
        self._pdi_thread = threading.Thread(target=self._pdi_worker, daemon=True)
        self._pdi_thread.start()

        self._pdi_col_width = len(self._format_pdi(self.average_PDI))

    def _format_pdi(self, values):
        return " " + str([f"{value:8.2f}" for value in values])

    def _pdi_worker(self):
        while True:
            item = self._pdi_queue.get()
            if item is None:
                break
            recorded_chunk, played_chunk = item
            pdi_val = self.pdi_model.compute_chunk_pdi(recorded_chunk, played_chunk)
            with self._pdi_lock:
                self.accumulated_PDI_per_cycle += pdi_val
                self._pdi_chunks_per_cycle += 1

    def compute(self):
        if self.original_chunks and self.received_chunks:
            recorded_chunk = self.original_chunks[0].copy()
            played_chunk = self.received_chunks[0].copy()
            self._pdi_queue.put((recorded_chunk, played_chunk))
        super().compute()

    def close(self):
        if not self._pdi_closed:
            self._pdi_closed = True
            self._pdi_queue.put(None)
            self._pdi_thread.join(timeout=2.0)
        super().close()

    def cycle_feedback(self):
        with self._pdi_lock:
            count = self._pdi_chunks_per_cycle
            if count > 0:
                self.average_PDI_per_cycle = self.accumulated_PDI_per_cycle / count
                self._pdi_cycles += 1
                self.average_PDI = self.moving_average(
                    self.average_PDI, self.average_PDI_per_cycle, self._pdi_cycles
                )
            else:
                self.average_PDI_per_cycle = np.zeros_like(self.average_PDI_per_cycle)
            self.accumulated_PDI_per_cycle[:] = 0.0
            self._pdi_chunks_per_cycle = 0

        super().cycle_feedback()

    def stats(self):
        return super().stats() + self._format_pdi(self.average_PDI_per_cycle)

    def first_line(self):
        return super().first_line() + " " * self._pdi_col_width

    def second_line(self):
        return super().second_line() + f"{'PDI':>{self._pdi_col_width}}"

    def separator(self):
        return super().separator() + "=" * self._pdi_col_width

    def averages(self):
        return super().averages() + self._format_pdi(self.average_PDI)

    def print_final_averages(self):
        super().print_final_averages()
        print(f"Average PDI (Perceptual Distortion Index) = {self.average_PDI}")


if __name__ == "__main__":
    minimal.parser.description = __doc__
    try:
        import argcomplete
    except ImportError:
        logging.warning("Unable to import argcomplete (optional)")
    else:
        try:
            argcomplete.autocomplete(minimal.parser)
        except Exception:
            logging.warning("argcomplete not working :-/")

    minimal.args = minimal.parser.parse_known_args()[0]
    if minimal.args.show_stats or minimal.args.show_samples or minimal.args.show_spectrum:
        intercom = PDI__verbose()
    else:
        intercom = PDI()

    try:
        intercom.run()
    except KeyboardInterrupt:
        minimal.parser.exit("\nSIGINT received.")
    finally:
        intercom.close()
        intercom.print_final_averages()
