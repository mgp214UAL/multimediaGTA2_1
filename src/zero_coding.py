#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

'''Entropy coding in the subband domain using zigzag mapping, FF-escape RLE, DEFLATE/alternative compressors, and optional static/dynamic dictionaries.'''

import argparse
from collections import OrderedDict
import logging
import os
import struct
import zlib
import bz2
import lzma

import numpy as np
import pywt

import minimal
import DEFLATE_raw
import BR_control_no
import ToH_MDCT_coding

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

try:
    import zstandard as zstd
except ImportError:
    zstd = None

try:
    import blosc2
except ImportError:
    blosc2 = None

try:
    import lz4.block
except ImportError:
    lz4 = None

try:
    import brotli
except ImportError:
    brotli = None

try:
    from isal import isal_zlib
except ImportError:
    isal_zlib = None


FLAG_USES_DICT = 0x01
FLAG_4_PLANES = 0x02

DEFAULT_MAX_ZDICT_BYTES = 32768
AVAILABLE_COMPRESSORS = ["zlib", "isal", "zstd", "blosc2", "lz4", "brotli", "lzma", "bz2"]


def _add_argument_safe(*args, **kwargs):
    """Register a CLI option on minimal.parser ignoring duplicate definitions."""
    try:
        minimal.parser.add_argument(*args, **kwargs)
    except argparse.ArgumentError:
        pass


_add_argument_safe(
    "--layer",
    type=str,
    default="toh_mdct",
    choices=["raw", "br", "mdct", "toh_mdct", "dwt", "wpt"],
    help="InterCom pipeline layer combined with Zero_Coding (default: toh_mdct)",
)
_add_argument_safe(
    "--compressor",
    type=str,
    default="zlib",
    choices=AVAILABLE_COMPRESSORS,
    help="Entropy compressor backend for RLE byte-planes (default: zlib)",
)
_add_argument_safe(
    "--compression_level",
    type=int,
    default=None,
    help="Optional compression level override for the selected compressor",
)
_add_argument_safe(
    "--plane_order",
    type=str,
    default="interleaved",
    choices=["interleaved", "concat", "per_channel"],
    help="Channel ordering within each byte-plane before RLE (default: interleaved)",
)
_add_argument_safe(
    "--dict_mode",
    type=str,
    default="none",
    choices=["none", "static", "dynamic"],
    help="Preset dictionary mode for DEFLATE/isal/zstd (default: none)",
)
_add_argument_safe(
    "--dict_path",
    type=str,
    default=None,
    help="Path to .npz file containing static per-plane dictionaries",
)
_add_argument_safe(
    "--sync_interval",
    type=int,
    default=16,
    help="Chunks between dictionary-free sync frames in dynamic dict mode (default: 16)",
)
_add_argument_safe(
    "--dyn_ref",
    type=str,
    default="prev",
    choices=["prev", "keyframe"],
    help="Reference frame policy in dynamic dict mode: previous chunk or last sync chunk (default: prev)",
)


def zigzag_encode(coeffs):
    """Map signed int32 coefficients to non-negative uint32 values via zigzag."""
    x = np.asarray(coeffs, dtype=np.int32)
    return ((x << 1) ^ (x >> 31)).view(np.uint32)


def zigzag_decode(encoded):
    """Invert zigzag mapping from uint32/int32 back to signed int32."""
    z = np.asarray(encoded, dtype=np.uint32)
    return ((z >> np.uint32(1)).astype(np.int32)) ^ -(z.astype(np.int32) & 1)


def rle_encode_plane(plane_bytes):
    """Apply FF-escape byte stuffing and trailing-zero truncation to a 1D uint8 byte-plane."""
    arr = np.asarray(plane_bytes, dtype=np.uint8)
    nz = np.nonzero(arr)[0]
    if len(nz) == 0:
        if len(arr) >= 2:
            return b"\xff\x00"
        return arr.tobytes()

    last_nz = int(nz[-1])
    trailing_zeros = len(arr) - 1 - last_nz
    if trailing_zeros >= 2:
        prefix = arr[: last_nz + 1].tobytes().replace(b"\xff", b"\xff\x01")
        return prefix + b"\xff\x00"
    return arr.tobytes().replace(b"\xff", b"\xff\x01")


def _rle_decode_segment(encoded, expected_len, start=0):
    """Decode one RLE-encoded segment of expected_len bytes starting at offset `start`."""
    out = bytearray()
    n = len(encoded)
    i = start
    while i < n and len(out) < expected_len:
        j = encoded.find(0xFF, i)
        if j == -1:
            take = min(n - i, expected_len - len(out))
            out.extend(encoded[i : i + take])
            i += take
            break
        if j > i:
            take = min(j - i, expected_len - len(out))
            out.extend(encoded[i : i + take])
            i += take
            if len(out) == expected_len:
                break
        if j + 1 >= n:
            raise ValueError("Truncated RLE escape sequence (dangling 0xFF).")
        marker = encoded[j + 1]
        if marker == 0x00:
            remaining = expected_len - len(out)
            if remaining > 0:
                out.extend(b"\x00" * remaining)
            i = j + 2
            break
        if marker == 0x01:
            out.append(0xFF)
            i = j + 2
        else:
            raise ValueError(f"Invalid RLE escape marker: 0x{marker:02X}")

    if len(out) != expected_len:
        raise ValueError(
            f"Decoded RLE plane length mismatch: expected {expected_len}, got {len(out)}"
        )
    return np.frombuffer(out, dtype=np.uint8), i


def rle_decode_plane(encoded, expected_len):
    """Decode a single FF-escape RLE byte-plane back to a 1D uint8 NumPy array."""
    data, offset = _rle_decode_segment(encoded, expected_len, start=0)
    if offset != len(encoded):
        raise ValueError(
            f"Unexpected trailing bytes after RLE stream: consumed {offset} of {len(encoded)}"
        )
    return data


def build_static_dictionaries(plane_samples, max_bytes=DEFAULT_MAX_ZDICT_BYTES):
    """Build per-plane static zdict buffers (most frequent/recent patterns at the end)."""
    dicts = []
    for samples in plane_samples:
        # Keep non-trivial RLE streams (len > 2), placing shorter/sparser or latest samples
        # toward the end so LZ77 matches use smaller backward distances.
        non_trivial = [bytes(s) for s in samples if len(s) > 2]
        if not non_trivial:
            dicts.append(b"\xff\x00")
            continue
        joined = bytearray()
        for s in non_trivial:
            joined.extend(s)
        if len(joined) > max_bytes:
            dicts.append(bytes(joined[-max_bytes:]))
        else:
            dicts.append(bytes(joined))
    return dicts


def save_static_dictionaries(path, dicts):
    """Save static per-plane dictionaries to a .npz file."""
    payload = {f"plane_{idx}": np.frombuffer(d, dtype=np.uint8) for idx, d in enumerate(dicts)}
    np.savez_compressed(path, **payload)


def load_static_dictionaries(path):
    """Load static per-plane dictionaries from a .npz file."""
    with np.load(path) as data:
        keys = sorted(data.files, key=lambda k: int(k.split("_")[1]))
        return [data[k].tobytes() for k in keys]


class ZeroCodingCodec:
    """Stateless/stateful byte-plane zigzag + RLE + entropy codec with optional dictionaries."""

    def __init__(
        self,
        frames_per_chunk=1024,
        number_of_channels=2,
        compressor="zlib",
        level=None,
        plane_order="interleaved",
        dict_mode="none",
        static_dicts=None,
        dict_path=None,
        sync_interval=16,
        dyn_ref="prev",
        max_history=64,
    ):
        self.frames_per_chunk = int(frames_per_chunk)
        self.number_of_channels = int(number_of_channels)
        self.compressor = compressor
        self.level = level
        self.plane_order = plane_order
        self.dict_mode = dict_mode
        self.sync_interval = max(1, int(sync_interval))
        self.dyn_ref = dyn_ref
        self.max_history = max(4, int(max_history))

        self._validate_backend()

        self._static_raw_dicts = None
        self._static_zstd_dicts = None
        self._static_zlib_bases = None

        if static_dicts is None and dict_path:
            static_dicts = load_static_dictionaries(dict_path)

        if self.dict_mode == "static":
            if not static_dicts:
                raise ValueError(
                    "Static dictionary mode requires `static_dicts` or a valid `--dict_path`."
                )
            if self.compressor not in ("zlib", "isal", "zstd"):
                raise ValueError(
                    f"Dictionary mode is supported for zlib/isal/zstd, got '{self.compressor}'."
                )
            self._prepare_static_dicts(static_dicts)

        if self.dict_mode == "dynamic" and self.compressor not in ("zlib", "isal", "zstd"):
            raise ValueError(
                f"Dynamic dictionary mode is supported for zlib/isal/zstd, got '{self.compressor}'."
            )

        # Cached compressor instances for the non-dictionary fast path
        self._zlib_base_no_dict = None
        self._zstd_params = None
        self._zstd_no_dict_c = None
        self._zstd_no_dict_d = None
        if self.compressor == "zlib":
            lvl = 9 if self.level is None else int(self.level)
            self._zlib_base_no_dict = zlib.compressobj(lvl, zlib.DEFLATED, -15)
        elif self.compressor == "zstd":
            lvl = 9 if self.level is None else int(self.level)
            self._zstd_params = zstd.ZstdCompressionParameters.from_level(
                lvl, write_content_size=0, write_checksum=0, write_dict_id=0
            )
            self._zstd_no_dict_c = zstd.ZstdCompressor(compression_params=self._zstd_params)
            self._zstd_no_dict_d = zstd.ZstdDecompressor()

        # Dynamic dictionary state (encoder and decoder)
        self._enc_count = 0
        self._prev_enc_chunk = None
        self._prev_enc_planes = None
        self._key_enc_chunk = None
        self._key_enc_planes = None
        self._dec_history = OrderedDict()
        self._pending = OrderedDict()
        self.missing_ref_count = 0
        self.recovered_pending_count = 0

    @classmethod
    def from_args(cls, **overrides):
        """Construct ZeroCodingCodec using minimal.args with optional keyword overrides."""
        args = minimal.args
        kwargs = {
            "frames_per_chunk": getattr(args, "frames_per_chunk", 1024),
            "number_of_channels": getattr(args, "number_of_channels", 2),
            "compressor": getattr(args, "compressor", "zlib"),
            "level": getattr(args, "compression_level", None),
            "plane_order": getattr(args, "plane_order", "interleaved"),
            "dict_mode": getattr(args, "dict_mode", "none"),
            "dict_path": getattr(args, "dict_path", None),
            "sync_interval": getattr(args, "sync_interval", 16),
            "dyn_ref": getattr(args, "dyn_ref", "prev"),
        }
        kwargs.update(overrides)
        return cls(**kwargs)

    def _validate_backend(self):
        missing_map = {
            "zstd": zstd,
            "blosc2": blosc2,
            "lz4": lz4,
            "brotli": brotli,
            "isal": isal_zlib,
        }
        if self.compressor in missing_map and missing_map[self.compressor] is None:
            raise ImportError(
                f"Compressor '{self.compressor}' is not installed in the active Python environment."
            )

    def _prepare_static_dicts(self, static_dicts):
        self._static_raw_dicts = [
            bytes(d) if (self.compressor == "zstd" and bytes(d)[:4] == b"\x37\xa4\x30\xec") else bytes(d)[-DEFAULT_MAX_ZDICT_BYTES:]
            for d in static_dicts
        ]
        if self.compressor == "zlib":
            lvl = 9 if self.level is None else int(self.level)
            self._static_zlib_bases = [
                zlib.compressobj(lvl, zlib.DEFLATED, -15, zdict=d) if d else None
                for d in self._static_raw_dicts
            ]
        elif self.compressor == "isal":
            # isal_zlib.Compress does not expose .copy(); keep raw dicts for compressobj
            pass
        elif self.compressor == "zstd":
            self._static_zstd_dicts = []
            for d in self._static_raw_dicts:
                if len(d) >= 8:
                    dtype = (
                        zstd.DICT_TYPE_FULLDICT
                        if d[:4] == b"\x37\xa4\x30\xec"
                        else zstd.DICT_TYPE_RAWCONTENT
                    )
                    self._static_zstd_dicts.append(
                        zstd.ZstdCompressionDict(d, dict_type=dtype)
                    )
                else:
                    self._static_zstd_dicts.append(None)

    def reset_dynamic_state(self):
        """Reset encoder and decoder history buffers."""
        self._enc_count = 0
        self._prev_enc_chunk = None
        self._prev_enc_planes = None
        self._key_enc_chunk = None
        self._key_enc_planes = None
        self._dec_history.clear()
        self._pending.clear()
        self.missing_ref_count = 0
        self.recovered_pending_count = 0

    def _extract_rle_planes(self, chunk):
        arr = np.asarray(chunk, dtype=np.int32)
        if arr.ndim == 1:
            arr = arr[:, None]
        channels = arr.shape[1]
        zu = zigzag_encode(arr)

        use_4_planes = bool(np.any(zu >= np.uint32(1 << 24)))
        shifts = (24, 16, 8, 0) if use_4_planes else (16, 8, 0)
        rle_planes = []

        for s in shifts:
            plane_2d = ((zu >> np.uint32(s)) & np.uint32(0xFF)).astype(np.uint8)
            if self.plane_order == "interleaved":
                rle_planes.append(rle_encode_plane(plane_2d.ravel()))
            elif self.plane_order == "concat":
                rle_planes.append(rle_encode_plane(plane_2d.T.ravel()))
            elif self.plane_order == "per_channel":
                rle_planes.append(
                    b"".join(rle_encode_plane(plane_2d[:, c]) for c in range(channels))
                )
            else:
                raise ValueError(f"Unknown plane_order: {self.plane_order}")

        return rle_planes, use_4_planes

    def _reconstruct_from_rle_planes(self, rle_planes, frames, channels):
        num_planes = len(rle_planes)
        shifts = (24, 16, 8, 0) if num_planes == 4 else (16, 8, 0)
        zu = np.zeros((frames, channels), dtype=np.uint32)

        for shift, rle in zip(shifts, rle_planes):
            if self.plane_order == "interleaved":
                plane_2d = rle_decode_plane(rle, frames * channels).reshape((frames, channels))
            elif self.plane_order == "concat":
                plane_2d = rle_decode_plane(rle, frames * channels).reshape((channels, frames)).T
            elif self.plane_order == "per_channel":
                plane_2d = np.empty((frames, channels), dtype=np.uint8)
                offset = 0
                for c in range(channels):
                    seg, offset = _rle_decode_segment(rle, frames, start=offset)
                    plane_2d[:, c] = seg
                if offset != len(rle):
                    raise ValueError(
                        f"Unexpected trailing bytes in per-channel RLE: {offset} != {len(rle)}"
                    )
            else:
                raise ValueError(f"Unknown plane_order: {self.plane_order}")

            zu |= plane_2d.astype(np.uint32) << np.uint32(shift)

        return zigzag_decode(zu)

    def _compress_plane(self, plane_idx, data, dyn_dict=None):
        if self.compressor == "zlib":
            if dyn_dict is not None:
                lvl = 9 if self.level is None else int(self.level)
                c = zlib.compressobj(lvl, zlib.DEFLATED, -15, zdict=dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:])
            elif self.dict_mode == "static" and plane_idx < len(self._static_zlib_bases):
                base = self._static_zlib_bases[plane_idx]
                c = base.copy() if base is not None else self._zlib_base_no_dict.copy()
            else:
                c = self._zlib_base_no_dict.copy()
            return c.compress(data) + c.flush()

        if self.compressor == "isal":
            lvl = 3 if self.level is None else int(self.level)
            if dyn_dict is not None:
                c = isal_zlib.compressobj(lvl, isal_zlib.DEFLATED, -15, zdict=dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:])
            elif self.dict_mode == "static" and plane_idx < len(self._static_raw_dicts):
                sd = self._static_raw_dicts[plane_idx]
                c = isal_zlib.compressobj(lvl, isal_zlib.DEFLATED, -15, zdict=sd) if sd else isal_zlib.compressobj(lvl, isal_zlib.DEFLATED, -15)
            else:
                c = isal_zlib.compressobj(lvl, isal_zlib.DEFLATED, -15)
            return c.compress(data) + c.flush()

        if self.compressor == "zstd":
            if dyn_dict is not None and len(dyn_dict) >= 8:
                zdict = zstd.ZstdCompressionDict(
                    dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:], dict_type=zstd.DICT_TYPE_RAWCONTENT
                )
                c = zstd.ZstdCompressor(dict_data=zdict, compression_params=self._zstd_params)
            elif self.dict_mode == "static" and plane_idx < len(self._static_zstd_dicts):
                zdict = self._static_zstd_dicts[plane_idx]
                if zdict is not None:
                    c = zstd.ZstdCompressor(dict_data=zdict, compression_params=self._zstd_params)
                else:
                    c = self._zstd_no_dict_c
            else:
                c = self._zstd_no_dict_c
            return c.compress(data)

        if self.compressor == "blosc2":
            return blosc2.compress(
                data,
                typesize=1,
                codec=blosc2.Codec.ZSTD,
                filter=blosc2.Filter.NOFILTER,
                clevel=9 if self.level is None else int(self.level),
            )

        if self.compressor == "lz4":
            return lz4.block.compress(data, mode="default")

        if self.compressor == "brotli":
            q = 6 if self.level is None else int(self.level)
            return brotli.compress(data, quality=q)

        if self.compressor == "lzma":
            return lzma.compress(data)

        if self.compressor == "bz2":
            return bz2.compress(data, compresslevel=9 if self.level is None else int(self.level))

        raise ValueError(f"Unsupported compressor: {self.compressor}")

    def _decompress_plane(self, plane_idx, comp_data, max_out, dyn_dict=None):
        if self.compressor == "zlib":
            if dyn_dict is not None:
                d = zlib.decompressobj(-15, zdict=dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:])
            elif self.dict_mode == "static" and plane_idx < len(self._static_raw_dicts):
                sd = self._static_raw_dicts[plane_idx]
                d = zlib.decompressobj(-15, zdict=sd) if sd else zlib.decompressobj(-15)
            else:
                d = zlib.decompressobj(-15)
            return d.decompress(comp_data) + d.flush()

        if self.compressor == "isal":
            if dyn_dict is not None:
                d = isal_zlib.decompressobj(-15, zdict=dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:])
            elif self.dict_mode == "static" and plane_idx < len(self._static_raw_dicts):
                sd = self._static_raw_dicts[plane_idx]
                d = isal_zlib.decompressobj(-15, zdict=sd) if sd else isal_zlib.decompressobj(-15)
            else:
                d = isal_zlib.decompressobj(-15)
            return d.decompress(comp_data) + d.flush()

        if self.compressor == "zstd":
            if dyn_dict is not None and len(dyn_dict) >= 8:
                zdict = zstd.ZstdCompressionDict(
                    dyn_dict[-DEFAULT_MAX_ZDICT_BYTES:], dict_type=zstd.DICT_TYPE_RAWCONTENT
                )
                d = zstd.ZstdDecompressor(dict_data=zdict)
                return d.decompress(comp_data, max_output_size=max_out)
            if self.dict_mode == "static" and plane_idx < len(self._static_zstd_dicts):
                zdict = self._static_zstd_dicts[plane_idx]
                if zdict is not None:
                    d = zstd.ZstdDecompressor(dict_data=zdict)
                    return d.decompress(comp_data, max_output_size=max_out)
            return self._zstd_no_dict_d.decompress(comp_data, max_output_size=max_out)

        if self.compressor == "blosc2":
            return blosc2.decompress(comp_data)

        if self.compressor == "lz4":
            return lz4.block.decompress(comp_data)

        if self.compressor == "brotli":
            return brotli.decompress(comp_data)

        if self.compressor == "lzma":
            return lzma.decompress(comp_data)

        if self.compressor == "bz2":
            return bz2.decompress(comp_data)

        raise ValueError(f"Unsupported compressor: {self.compressor}")

    def pack(self, chunk_number, chunk):
        """Zigzag-map, RLE-encode byte-planes, compress, and serialize a chunk."""
        rle_planes, use_4_planes = self._extract_rle_planes(chunk)
        num_planes = len(rle_planes)

        uses_dict = False
        ref_chunk_number = 0
        ref_planes = None

        if self.dict_mode == "dynamic":
            is_sync = (self._enc_count % self.sync_interval == 0)
            if not is_sync:
                if self.dyn_ref == "prev" and self._prev_enc_planes is not None:
                    ref_chunk_number = self._prev_enc_chunk
                    ref_planes = self._prev_enc_planes
                    uses_dict = True
                elif self.dyn_ref == "keyframe" and self._key_enc_planes is not None:
                    ref_chunk_number = self._key_enc_chunk
                    ref_planes = self._key_enc_planes
                    uses_dict = True

            if is_sync or not uses_dict:
                self._key_enc_chunk = chunk_number
                self._key_enc_planes = rle_planes
            self._prev_enc_chunk = chunk_number
            self._prev_enc_planes = rle_planes
            self._enc_count += 1

        comp_planes = []
        for idx, rle_data in enumerate(rle_planes):
            dyn_d = None
            if uses_dict and ref_planes is not None:
                # Align plane index from the LSB end in case 3-plane and 4-plane chunks mix
                ref_idx = idx - (num_planes - len(ref_planes))
                if 0 <= ref_idx < len(ref_planes):
                    dyn_d = ref_planes[ref_idx]
            comp_planes.append(self._compress_plane(idx, rle_data, dyn_dict=dyn_d))

        flags = (FLAG_USES_DICT if uses_dict else 0) | (FLAG_4_PLANES if use_4_planes else 0)
        header = bytearray(struct.pack("!HB", chunk_number & 0xFFFF, flags))
        if uses_dict:
            header.extend(struct.pack("!H", ref_chunk_number & 0xFFFF))
        header.extend(
            struct.pack("!" + "H" * (num_planes - 1), *[len(c) for c in comp_planes[:-1]])
        )
        return bytes(header) + b"".join(comp_planes)

    def _store_dec_history(self, chunk_number, rle_planes):
        if chunk_number in self._dec_history:
            self._dec_history.move_to_end(chunk_number)
        self._dec_history[chunk_number] = rle_planes
        while len(self._dec_history) > self.max_history:
            self._dec_history.popitem(last=False)

    def unpack(self, packed_chunk):
        """Deserialize, decompress, RLE-decode, and inverse-zigzag a packed chunk."""
        (chunk_number, flags) = struct.unpack("!HB", packed_chunk[:3])
        uses_dict = bool(flags & FLAG_USES_DICT)
        use_4_planes = bool(flags & FLAG_4_PLANES)
        num_planes = 4 if use_4_planes else 3
        offset = 3

        ref_chunk_number = None
        ref_planes = None
        if uses_dict:
            (ref_chunk_number,) = struct.unpack("!H", packed_chunk[offset : offset + 2])
            offset += 2
            ref_planes = self._dec_history.get(ref_chunk_number)
            if ref_planes is None:
                self.missing_ref_count += 1
                self._pending[chunk_number] = (ref_chunk_number, packed_chunk)
                while len(self._pending) > self.max_history:
                    self._pending.popitem(last=False)
                return chunk_number, None

        len_bytes = 2 * (num_planes - 1)
        lengths = struct.unpack("!" + "H" * (num_planes - 1), packed_chunk[offset : offset + len_bytes])
        offset += len_bytes

        comp_planes = []
        for length in lengths:
            comp_planes.append(packed_chunk[offset : offset + length])
            offset += length
        comp_planes.append(packed_chunk[offset:])

        frames = self.frames_per_chunk
        channels = self.number_of_channels
        # Worst-case RLE expansion if every byte is 0xFF (plus optional 2-byte per-channel margin)
        max_out = 2 * frames * channels + 16

        rle_planes = []
        for idx, comp_data in enumerate(comp_planes):
            dyn_d = None
            if uses_dict and ref_planes is not None:
                ref_idx = idx - (num_planes - len(ref_planes))
                if 0 <= ref_idx < len(ref_planes):
                    dyn_d = ref_planes[ref_idx]
            rle_planes.append(self._decompress_plane(idx, comp_data, max_out, dyn_dict=dyn_d))

        if self.dict_mode == "dynamic":
            self._store_dec_history(chunk_number, rle_planes)
            self._pending.pop(chunk_number, None)

        decoded = self._reconstruct_from_rle_planes(rle_planes, frames, channels)
        return chunk_number, decoded

    def drain_resolved_pending(self):
        """Decode any buffered out-of-order chunks whose reference chunk has now arrived."""
        resolved = []
        if self.dict_mode != "dynamic" or not self._pending:
            return resolved

        progressed = True
        while progressed:
            progressed = False
            for pending_cn in list(self._pending.keys()):
                ref_cn, pending_pkt = self._pending[pending_cn]
                if ref_cn in self._dec_history:
                    del self._pending[pending_cn]
                    cn, decoded = self.unpack(pending_pkt)
                    if decoded is not None:
                        self.recovered_pending_count += 1
                        resolved.append((cn, decoded))
                        progressed = True
        return resolved


class Zero_Coding(DEFLATE_raw.DEFLATE_Raw):
    """Entropy coding InterCom layer replacing DEFLATE_BytePlanes3 with zigzag + RLE."""

    def __init__(self, **zc_kwargs):
        super().__init__()
        logging.info(__doc__)
        self._zc_engine = ZeroCodingCodec.from_args(**zc_kwargs)

    def pack(self, chunk_number, chunk):
        return self._zc_engine.pack(chunk_number, chunk)

    def unpack(self, packed_chunk):
        chunk_number, chunk = self._zc_engine.unpack(packed_chunk)
        if chunk is None:
            return chunk_number, np.zeros(
                (minimal.args.frames_per_chunk, minimal.args.number_of_channels),
                dtype=np.int32,
            )
        return chunk_number, chunk


class Zero_Coding__verbose(Zero_Coding, DEFLATE_raw.DEFLATE_Raw__verbose):
    """Verbose stats version of Zero_Coding."""

    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self.unpack = self._verbose_unpack

    def _verbose_unpack(self, packed_chunk):
        len_packed_chunk = len(packed_chunk)
        if minimal.args.number_of_channels != 2:
            self.bps[0] += len_packed_chunk * 8
        else:
            self.bps[0] += len_packed_chunk * 4
            self.bps[1] += len_packed_chunk * 4
        return Zero_Coding.unpack(self, packed_chunk)


class _ZeroCodingTransformMixin:
    """Mixin routing upper InterCom transform/quantization layers through ZeroCodingCodec."""

    def _init_zero_coding(self, **zc_kwargs):
        self._zc_engine = ZeroCodingCodec.from_args(**zc_kwargs)

    def pack(self, chunk_number, chunk):
        if hasattr(self, "analyze"):
            chunk = self.analyze(chunk)
        quantized = self.quantize(chunk)
        return self._zc_engine.pack(chunk_number, quantized)

    def unpack(self, packed_chunk):
        chunk_number, quantized = self._zc_engine.unpack(packed_chunk)
        if quantized is None:
            quantized = np.zeros(
                (minimal.args.frames_per_chunk, minimal.args.number_of_channels),
                dtype=np.int32,
            )
        dequantized = self.dequantize(quantized)
        if hasattr(self, "synthesize"):
            dequantized = self.synthesize(dequantized)
        return chunk_number, dequantized


class _ZeroCodingVerboseMixin:
    """Verbose stats mixin for transformed Zero_Coding layers."""

    def _init_verbose_unpack(self):
        self.unpack = self._verbose_unpack

    def _verbose_unpack(self, packed_chunk):
        len_packed_chunk = len(packed_chunk)
        if minimal.args.number_of_channels != 2:
            self.bps[0] += len_packed_chunk * 8
        else:
            self.bps[0] += len_packed_chunk * 4
            self.bps[1] += len_packed_chunk * 4
        return super().unpack(packed_chunk)


class Zero_Coding_BR_Control(_ZeroCodingTransformMixin, BR_control_no.BR_Control_No):
    """Uniform dead-zone quantization + Zero_Coding entropy layer (no transform)."""

    def __init__(self, **zc_kwargs):
        super().__init__()
        self._init_zero_coding(**zc_kwargs)


class Zero_Coding_BR_Control__verbose(
    _ZeroCodingVerboseMixin, Zero_Coding_BR_Control, BR_control_no.BR_Control_No__verbose
):
    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self._init_verbose_unpack()


class Zero_Coding_MDCT(_ZeroCodingTransformMixin, ToH_MDCT_coding.Temporal_MDCT):
    """Stereo MST + overlapped MDCT + uniform quantization + Zero_Coding."""

    def __init__(self, **zc_kwargs):
        super().__init__()
        self._init_zero_coding(**zc_kwargs)


class Zero_Coding_MDCT__verbose(
    _ZeroCodingVerboseMixin, Zero_Coding_MDCT, ToH_MDCT_coding.Temporal_MDCT__verbose
):
    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self._init_verbose_unpack()


class Zero_Coding_ToH_MDCT(_ZeroCodingTransformMixin, ToH_MDCT_coding.ToH_MDCT):
    """Stereo MST + overlapped MDCT + ToH perceptual quantization + Zero_Coding."""

    def __init__(self, **zc_kwargs):
        super().__init__()
        self._init_zero_coding(**zc_kwargs)


class Zero_Coding_ToH_MDCT__verbose(
    _ZeroCodingVerboseMixin, Zero_Coding_ToH_MDCT, ToH_MDCT_coding.ToH_MDCT__verbose
):
    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self._init_verbose_unpack()


def _clamp_wavelet_levels():
    """Ensure wavelet overlap never exceeds frames_per_chunk when testing small chunks."""
    wav = pywt.Wavelet(minimal.args.wavelet_name)
    max_len = max(wav.dec_len, wav.rec_len)
    levels = int(minimal.args.levels) if minimal.args.levels else 4
    while levels > 1 and max_len * (1 << levels) > minimal.args.frames_per_chunk:
        levels -= 1
    minimal.args.levels = str(levels)


class Zero_Coding_DWT(_ZeroCodingTransformMixin, Temporal_Overlapped_DWT):
    """Stereo MST + overlapped DWT + uniform quantization + Zero_Coding."""

    def __init__(self, **zc_kwargs):
        _clamp_wavelet_levels()
        super().__init__()
        self._init_zero_coding(**zc_kwargs)


class Zero_Coding_DWT__verbose(
    _ZeroCodingVerboseMixin, Zero_Coding_DWT, Temporal_Overlapped_DWT__verbose
):
    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self._init_verbose_unpack()


class Zero_Coding_WPT(_ZeroCodingTransformMixin, Temporal_Overlapped_WPT):
    """Stereo MST + overlapped WPT + uniform quantization + Zero_Coding."""

    def __init__(self, **zc_kwargs):
        _clamp_wavelet_levels()
        super().__init__()
        self._init_zero_coding(**zc_kwargs)


class Zero_Coding_WPT__verbose(
    _ZeroCodingVerboseMixin, Zero_Coding_WPT, Temporal_Overlapped_WPT__verbose
):
    def __init__(self, **zc_kwargs):
        super().__init__(**zc_kwargs)
        self._init_verbose_unpack()


try:
    import argcomplete  # <tab> completion for argparse.
except ImportError:
    logging.warning("Unable to import argcomplete (optional)")


if __name__ == "__main__":
    minimal.parser.description = __doc__
    try:
        argcomplete.autocomplete(minimal.parser)
    except Exception:
        logging.warning("argcomplete not working :-/")

    minimal.args = minimal.parser.parse_known_args()[0]
    verbose = (
        minimal.args.show_stats
        or minimal.args.show_samples
        or minimal.args.show_spectrum
    )

    layer_map = {
        "raw": (Zero_Coding, Zero_Coding__verbose),
        "br": (Zero_Coding_BR_Control, Zero_Coding_BR_Control__verbose),
        "mdct": (Zero_Coding_MDCT, Zero_Coding_MDCT__verbose),
        "toh_mdct": (Zero_Coding_ToH_MDCT, Zero_Coding_ToH_MDCT__verbose),
        "dwt": (Zero_Coding_DWT, Zero_Coding_DWT__verbose),
        "wpt": (Zero_Coding_WPT, Zero_Coding_WPT__verbose),
    }
    cls_std, cls_verb = layer_map[minimal.args.layer]
    intercom = cls_verb() if verbose else cls_std()

    try:
        intercom.run()
    except KeyboardInterrupt:
        minimal.parser.exit("\nSIGINT received")
    finally:
        intercom.print_final_averages()
