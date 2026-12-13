#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

"""Capa de InterCom que muestra el PQI por canal."""

import logging
import queue
import threading

import numpy as np

import minimal
from simultaneous_masking import (
    Simultaneous_Masking,
    Simultaneous_Masking__verbose,
    hz_to_bark,
    spreading_function_db,
)
from ToH_MDCT_coding import threshold_of_hearing

DEFAULT_FULL_SCALE_SPL = 96.0
DEFAULT_MASKING_OFFSET_DB = 15.0
DEFAULT_NUM_BARK_BANDS = 48
INT16_FULL_SCALE = 32768.0


minimal.parser.add_argument(
    "--full_scale_spl",
    type=float,
    default=DEFAULT_FULL_SCALE_SPL,
    help="Nivel en dB SPL de una sinusoide a escala completa (por defecto, 96)",
)


class PerceptualQualityModel:
    def __init__(
        self,
        sample_rate,
        chunk_size,
        full_scale_spl=DEFAULT_FULL_SCALE_SPL,
        masking_offset_db=DEFAULT_MASKING_OFFSET_DB,
        num_bark_bands=DEFAULT_NUM_BARK_BANDS,
    ):
        self.sample_rate = float(sample_rate)
        self.chunk_size = int(chunk_size)
        self.full_scale_spl = float(full_scale_spl)
        self.masking_offset_db = float(masking_offset_db)

        # Ventana de Hann y pesos de la FFT de un solo lado.
        self.window = np.hanning(self.chunk_size).astype(np.float64)
        window_energy = float(np.sum(self.window ** 2))
        self.rfft_scale = np.full(self.chunk_size // 2 + 1, 2.0, dtype=np.float64)
        self.rfft_scale[0] = 1.0
        if self.chunk_size % 2 == 0:
            self.rfft_scale[-1] = 1.0

        # La potencia de una sinusoide a escala completa corresponde a 96 dB SPL por defecto.
        self.power_calibration = (10.0 ** (self.full_scale_spl / 10.0)) / (
            self.chunk_size * window_energy * (INT16_FULL_SCALE ** 2 / 2.0)
        )

        # Cada columna de band_matrix asigna un bin positivo a su banda Bark.
        freqs = np.fft.rfftfreq(self.chunk_size, d=1.0 / self.sample_rate)
        barks = hz_to_bark(freqs)
        edges = np.linspace(0.0, barks[-1], num_bark_bands + 1)
        bands = [
            (barks >= low) & (barks < high) & (freqs > 0)
            for low, high in zip(edges[:-1], edges[1:])
        ]
        bands[-1][-1] = True
        self.band_matrix = np.array([band for band in bands if band.any()], dtype=float)
        self.num_bands = len(self.band_matrix)
        centers_hz = (self.band_matrix @ freqs) / self.band_matrix.sum(axis=1)
        centers_bark = hz_to_bark(centers_hz)
        self.static_toh_lin = 10 ** (threshold_of_hearing(np.maximum(centers_hz, 20)) / 10)

        # La energía de una banda también enmascara parte del ruido de las bandas cercanas.
        distance = centers_bark[:, None] - centers_bark[None, :]
        self.spreading_matrix = 10 ** (spreading_function_db(distance) / 10)
        self.mask_factor = 10 ** (-self.masking_offset_db / 10)

    def band_powers(self, chunk):
        spectrum = np.fft.rfft(chunk * self.window[:, None], axis=0)
        power = np.abs(spectrum) ** 2 * self.rfft_scale[:, None]
        return (self.band_matrix @ power) * self.power_calibration

    def compute_chunk_pqi(self, reference_chunk, test_chunk):
        reference = np.asarray(reference_chunk, dtype=float)
        test = np.asarray(test_chunk, dtype=float)
        mono = reference.ndim == 1
        if mono:
            reference = reference[:, None]
            test = test[:, None]

        signal_power = self.band_powers(reference)
        noise_power = self.band_powers(test - reference)
        masking = (self.spreading_matrix @ signal_power) * self.mask_factor
        threshold = np.maximum(self.static_toh_lin[:, None], masking)
        pqi = 1 / (1 + (noise_power / threshold).mean(axis=0))
        return float(pqi[0]) if mono else pqi


class PQI(Simultaneous_Masking):
    pass


class PQI__verbose(PQI, Simultaneous_Masking__verbose):
    def __init__(self):
        super().__init__()
        num_channels = minimal.args.number_of_channels
        self.pqi_model = PerceptualQualityModel(
            sample_rate=minimal.args.frames_per_second,
            chunk_size=minimal.args.frames_per_chunk,
            full_scale_spl=getattr(minimal.args, "full_scale_spl", DEFAULT_FULL_SCALE_SPL),
        )

        self.average_PQI = np.zeros(num_channels, dtype=np.float64)
        self.accumulated_PQI_per_cycle = np.zeros(num_channels, dtype=np.float64)
        self.average_PQI_per_cycle = np.zeros(num_channels, dtype=np.float64)
        self._pqi_chunks_per_cycle = 0
        self._pqi_cycles = 0

        self._pqi_lock = threading.Lock()
        self._pqi_queue = queue.Queue()
        self._pqi_closed = False
        self._pqi_thread = threading.Thread(target=self._pqi_worker, daemon=True)
        self._pqi_thread.start()

        self._pqi_col_width = len(self._format_pqi(self.average_PQI))

    def _format_pqi(self, values):
        return " " + str([f"{value:.3f}" for value in values])

    def _pqi_worker(self):
        while True:
            item = self._pqi_queue.get()
            if item is None:
                break
            recorded_chunk, played_chunk = item
            pqi_val = self.pqi_model.compute_chunk_pqi(recorded_chunk, played_chunk)
            with self._pqi_lock:
                self.accumulated_PQI_per_cycle += pqi_val
                self._pqi_chunks_per_cycle += 1

    def _record_IO_and_play(self, ADC, DAC, frames, time, status):
        # La capa base solo guarda los originales en la ruta de lectura de archivos.
        super()._record_IO_and_play(ADC, DAC, frames, time, status)
        self.original_chunks.append(ADC.copy())
        self.compute()

    def compute(self):
        if self.original_chunks and self.received_chunks:
            recorded_chunk = self.original_chunks[0].copy()
            played_chunk = self.received_chunks[0].copy()
            self._pqi_queue.put((recorded_chunk, played_chunk))
        super().compute()

    def close(self):
        if not self._pqi_closed:
            self._pqi_closed = True
            self._pqi_queue.put(None)
            self._pqi_thread.join(timeout=2.0)
        super().close()

    def cycle_feedback(self):
        with self._pqi_lock:
            count = self._pqi_chunks_per_cycle
            if count > 0:
                self.average_PQI_per_cycle = self.accumulated_PQI_per_cycle / count
                self._pqi_cycles += 1
                self.average_PQI = self.moving_average(
                    self.average_PQI, self.average_PQI_per_cycle, self._pqi_cycles
                )
            else:
                self.average_PQI_per_cycle = np.zeros_like(self.average_PQI_per_cycle)
            self.accumulated_PQI_per_cycle[:] = 0.0
            self._pqi_chunks_per_cycle = 0

        super().cycle_feedback()

    def stats(self):
        return super().stats() + self._format_pqi(self.average_PQI_per_cycle)

    def first_line(self):
        return super().first_line() + " " * self._pqi_col_width

    def second_line(self):
        return super().second_line() + f"{'PQI':>{self._pqi_col_width}}"

    def separator(self):
        return super().separator() + "=" * self._pqi_col_width

    def averages(self):
        return super().averages() + self._format_pqi(self.average_PQI)

    def print_final_averages(self):
        super().print_final_averages()
        print(f"Average PQI (Perceptual Quality Index) = {self.average_PQI}")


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
        intercom = PQI__verbose()
    else:
        intercom = PQI()

    try:
        intercom.run()
    except KeyboardInterrupt:
        minimal.parser.exit("\nSIGINT received.")
    finally:
        intercom.close()
        intercom.print_final_averages()
