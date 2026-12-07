# Entropy Coding in the Subband Domain

[Vicente González Ruiz](https://vicente-gonzalez-ruiz.github.io/)& [Savíns Puertas Martín](https://hpca.ual.es/~savins/)

December 3, 2026

### 1 Description

The data (entropy) compressor used so far only takes into account that the samples
(or coefficients, depending on whether we use the transform(s)) that, when
compressed by byte planes, may contain a significant number of zeros, thus
increasing the compression ratio. Furthermore, we know that the coefficients
tend towards zero as their frequency increases, even without perceptual
quantization.


### 2 What you have to do?

Implement an entropy coding algorithm, based on RLE (Run-Length Encoding), that
exploits the fact that, starting from a certain coefficient (always beginning with the
lowest frequencies), and processing the coefficients by byte planes, from a certain
point onward, all the remaining bytes in that bytes-plane are zero. To do
this:

1. Make all coefficients non-negative using the [zigzag](https://en.wikipedia.org/wiki/Variable-length_quantity#Zigzag_encoding) mapping

   z={2xifx≥0,−2x−1ifx<0,

   that interleaves positive and negative values (0→0, −1→1, 1→2, −2→3, 2→4, …), and that must be
    inverted during decoding. Using 24-bit integers, the smallest offset that makes
    all coefficients non-negative is 223=8388608 (80 00 00 in hexadecimal), which, for
    example, would map 0 to 80 00 00 and −1 to 7F FF FF. Unlike adding this



    offset, the zigzag mapping preserves the 00-bytes in the most significant
    byte-planes of the coefficients with small magnitude, independently of their
    sign:






   ```
        x      Two’s complement  Offset (+2^23)  Zigzag
        ------ ----------------- --------------- ---------
             0 00 00 00          80 00 00        00 00 00
             5 00 00 05          80 00 05        00 00 0A
            -1 FF FF FF          7F FF FF        00 00 01
            -5 FF FF FB          7F FF FB        00 00 09
           300 00 01 2C          80 01 2C        00 02 58
          -300 FF FE D4          7F FE D4        00 02 57
   ```


    Using int32 NumPy arrays, the zigzag mapping can be computed as
    `z = (x << 1) ^ (x >> 31)`, and its inverse as `x = (z >> 1) ^ -(z & 1)`.


2. Using the byte FF as a zero-escape marker, implement this “byte stuffing”
    technique:






   ```
        Example                    Original Data    Stuffed/Encoded Data Comment
        -------------------------- ---------------- -------------------- -------------------------------------
        Normal data                [05, 12, 08]     [05, 12, 08]         Neither compression nor expansion :-|
        Data has the marker        [05, FF, 08]     [05, FF, 01, 08]     Expansion :-(
        End with zeros             [05, 00, 00, 00] [05, FF, 00]         Compression :-)
        End with ones (unexpected) [05, 01, 01, 01] [05, 01, 01, 01]     Neither compression nor expansion :-|
        Stuffed data               [05, FF, 01, 08] [05, FF, 01, 01, 08] Expansion :-(
   ```


    Since FF is used as a marker (FF 00 means “zeros until the end of the
    byte-plane”), an FF that appears in the data would be confused with it during
    decoding, so the stuffing byte 01 is appended after it (FF 01) to indicate that it
    is a literal FF. Obviously, the decoded data should exactly match the original
    data.


3. Encode each RLE-encoded byte-plane using DEFLATE.

Test also other general-purpose data compressors instead of [zlib](https://docs.python.org/3/library/zlib.html), and compare
them in speed and compression ratio. Notice that the byte-planes are small (a few
KB), so the overhead of the headers and the lack of a “warmed-up” dictionary can be
significant. Some alternatives are:


1. [Zstandard](https://pypi.org/project/zstandard/) (also available as compression.zstd since Python 3.14): fast
    and with a high compression ratio. It allows to train a dictionary with
    sample data, which is especially useful for small blocks.

2. [Blosc2](https://www.blosc.org/python-blosc2/): designed for numerical arrays. Its shuffle filter splits the data into
    byte-planes (or bit-planes) before compressing them with LZ4, Zstd or
    zlib.

3. [LZ4](https://pypi.org/project/lz4/): the fastest, but with a lower compression ratio.




4. [Brotli](https://pypi.org/project/Brotli/): high compression ratio, but slow at its highest levels.

5. [LZMA](https://docs.python.org/3/library/lzma.html) and [bzip2](https://docs.python.org/3/library/bz2.html): high compression ratio, but probably too slow for real
    time.

6. [ISA-L](https://pypi.org/project/isal/): a faster drop-in replacement of zlib (same DEFLATE format).

#### Optional: using a preset dictionary (zdict)

DEFLATE accepts a preset dictionary ( [zdict](https://docs.python.org/3/library/zlib.html#zlib.compressobj)), a sequence of up to 32 KB that both,
the compressor and the decompressor, load in their sliding window before processing
the data. Thus, the LZ77 stage can find matches in the dictionary from the very first
byte of the byte-plane. Notice that:

- The dictionary only helps the LZ77 stage: the Huffman tables are still
   computed and sent in each block. Therefore, the data must contain exact
   copies of byte sequences of the dictionary (having similar statistics is not
   enough).

- Both ends must use the same dictionary (in raw mode, wbits=-15, no
   dictionary identifier is transmitted).

- Closer matches are cheaper, so the most useful content should be placed
   at the end of the dictionary.

In Python:




```
import zlib

# Compressor: built once, and copied for each byte-plane
base = zlib.compressobj(9, zlib.DEFLATED, -15, zdict=dictionary)
c = base.copy()  # avoids processing the dictionary again
compressed = c.compress(plane) + c.flush()

# Decompressor
d = zlib.decompressobj(-15, zdict=dictionary)
plane = d.decompress(compressed) + d.flush()
```

Try (at least) these two alternatives:


1. Static dictionaries: one for each byte-plane, built offline from
    RLE-encoded byte-planes of some recordings, and shared by both
    interlocutors. Robust against packet losses.

2. Dynamic dictionaries: use the same (RLE-encoded) byte-plane of the
    previous chunk as the dictionary, exploiting the temporal correlation
    between consecutive chunks. Notice that, if the previous chunk is lost
    (or arrives late), the current chunk cannot be decoded. Propose (and
    implement) a solution for this problem (for example, indicating in the
    header the number of the reference chunk, using an older reference chunk,
    or sending periodically chunks compressed without a dictionary).

Measure the length of the compressed byte-planes with and without dictionary, for each
byte-plane and as a function of the quantization step size.


### 3 Deliverables

A new InterCom layer named `zero_coding.py` (do not modify `DEFLATE_raw.py`.).
Write the code in a notebook, along with an evaluation of all the encoding techniques
you have tested.





### 4 Resources

1. [zlib — Compression compatible with gzip](https://docs.python.org/3/library/zlib.html).

2. [RFC 1951: DEFLATE Compressed Data Format Specification](https://www.rfc-editor.org/rfc/rfc1951).

3. [RFC 8878: Zstandard Compression and the application/zstd Media\\
    Type](https://www.rfc-editor.org/rfc/rfc8878).