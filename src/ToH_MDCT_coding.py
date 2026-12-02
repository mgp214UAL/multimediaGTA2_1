#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

'''Cuantización de los coeficientes MDCT según el umbral de audición.'''

import numpy as np

import minimal
from temporal_MDCT_coding import Temporal_MDCT, Temporal_MDCT__verbose


def threshold_of_hearing(frequencies_hz):
    f = frequencies_hz / 1000
    return 3.64 * f**-0.8 - 6.5 * np.exp(-0.6 * (f - 3.3)**2) + 0.001 * f**4


class ToH_MDCT(Temporal_MDCT):
    def __init__(self):
        super().__init__()
        band_width = minimal.args.frames_per_second / (2 * self.N)
        self.frequencies = (np.arange(self.N) + 0.5) * band_width
        threshold = threshold_of_hearing(self.frequencies)
        self.shifted_threshold = threshold - threshold.max()

    def band_steps(self):
        return np.maximum(1, self.quantization_step_size + self.shifted_threshold)

    def quantize(self, chunk):
        return (chunk / self.band_steps()[:, None]).astype(np.int32)

    def dequantize(self, quantized_chunk):
        return quantized_chunk * self.band_steps()[:, None]


class ToH_MDCT__verbose(ToH_MDCT, Temporal_MDCT__verbose):
    pass


if __name__ == "__main__":
    minimal.parser.description = __doc__
    try:
        import argcomplete
    except ImportError:
        pass
    else:
        argcomplete.autocomplete(minimal.parser)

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
