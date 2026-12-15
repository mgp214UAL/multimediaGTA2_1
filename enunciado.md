# Perceptual Distortion Index

[Vicente González Ruiz](https://vicente-gonzalez-ruiz.github.io/)& [Savíns Puertas Martín](https://hpca.ual.es/~savins/)

December 10, 2026

When evaluating audio compressed with a perceptual (lossy) codec, you typically
want objective metrics that correlate well with human hearing, not just with
the signal difference. For example, two reconstructions with the same MSE
(Mean Square Error) can sound very different: if the quantization noise
lies below the (static or dynamic) Threshold of Hearing (ToH) it will be
inaudible, but if it is concentrated in the frequencies where our ear is most
sensitive, it will be clearly perceived \[ [1](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#Xbosi2003intro)\]. In this milestone, you will define a
Perceptual Distortion Index (PDI), a non-negative number that measures the
audible distortion of the audio reconstructed by InterCom (0 meaning that no
distortion is perceived, i.e., maximum quality), and you will show it in InterCom,
next to the RMSE (Root Mean Square Error) and the SNR (Signal-to-Noise
Ratio).


### 1 A perceptual metric example: PEAQ — ITU-R BS.1387

ITU-R BS.1387 \[ [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XITU-R_BS1387)\] is an international audio quality assessment standard established
by the International Telecommunication Union Radiocommunication Sector.
Commonly known as PEAQ (Perceptual Evaluation of Audio Quality), it defines
objective methods to predict the perceived sound quality of audio codecs and
broadcast systems. It is widely used for testing perceptual audio coders such as MP3,
AAC, and others \[ [1](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#Xbosi2003intro)\].

PEAQ compares a reference signal (the original audio) with a test signal (the
decoded audio) in three steps \[ [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XITU-R_BS1387), [5](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#Xthiede2000PEAQ)\]:


1. Ear model. Both signals are processed by a model of the peripheral
    auditory system (FFT-based in the Basic version, and FFT plus a filter



    bank in the Advanced version) that maps them to [a perceptual frequency\
    scale](https://en.wikipedia.org/wiki/Bark_scale), applies the frequency response of the outer and middle ear \[ [3](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#Xvruiz__HAS)\], and
    models [simultaneous](https://tecnologias-multimedia.github.io/contents/simultaneous_masking/) and [temporal](https://en.wikipedia.org/wiki/Auditory_masking#Temporal_masking) masking \[ [6](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XW-temporal_masking)\].

2. Model Output Variables (MOVs). A set of features[1](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#fn1x0)
    (11 in the Basic version and 5 in the Advanced one) is computed by
    comparing the internal representations of both signals, for example, the
    Noise-to-Mask Ratio (NMR) \[ [2](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#Xbrandenburg1987NMR)\] (see also \[ [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XITU-R_BS1387), Annex 1, Attachment 4,
    §4.2\]), the loudness of the distortion, or changes in the bandwidth. Notice
    that the Advanced version, although it uses fewer MOVs, is designed to
    be more accurate, since it relies on a more elaborate ear model.

3. Cognitive model. A small neural network, trained with the results of
    listening tests, maps the MOVs to a single number called the Objective
    Difference Grade (ODG), which ranges from 0 (imperceptible difference) to
    −4 (very annoying difference).

Notice that PEAQ was designed for signals sampled at 48 kHz, while InterCom
usually works at 44.1 kHz.


### 2 A simpler alternative based on the ToH

We know that a reconstructed chunk A^ is perceptually indistinguishable from its
original A when the quantization error is smaller than the ToH. Let A^ and A
be the (frequency) decompositions in subbands of the chunks A^ and A. Let

(1)E=A−A^

be the quantization error in the subband domain. Let Pk (see Eq. (8) of
the milestone [Perceptual Coding Considering the Threshold of Hearing](https://tecnologias-multimedia.github.io/contents/threshold_of_hearing/))
be the maximum power that the quantization noise can reach in the
k-th subband before it starts to be audible (if simultaneous masking is
considered, use the dynamic ToH produced by A instead of the static
one).[2](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#fn2x0)
Let Ek be the k-th subband of E, and Ek\[i\] its i-th coefficient. We define the PDI as

(2)PDI=1N∑k∑i{Ek\[i\]2Pkif Ek\[i\]2>Pk,0otherwise,

where N is the number of coefficients of E (per channel), so that the PDI



does not depend on the chunk size. Notice that the inaudible errors are
ignored, and that the audible ones are divided by Pk, i.e., the same error
contributes more to the PDI in those subbands where the ear is more
sensitive.[3](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#fn3x0)
Therefore, if A^=A, then PDI=0. And the bigger the audible error, the bigger the PDI.


#### 2.1 Expected behavior

The PDI must satisfy that:


1. PDI=0 when A^=A (maximum quality).

2. If no coefficient of E exceeds the (static or dynamic) ToH, i.e., if Ek\[i\]2≤Pk for all k
    and i (a perceptually transparent reconstruction), then PDI=0.

3. The PDI tends to increase with the quantization step size, when the
    quantization error is perceptible.

### 3 Deliverables

#### 3.1 A new InterCom layer

Write a new InterCom layer, in a Python module named `PDI.py`, that computes the
PDI of the played audio (A^) with respect to the recorded audio (A), and that shows it
when the parameter `--show_stats` is used. The layer should satisfy the following
requirements:


1. It must extend your `simultaneous_masking.py`, and therefore, use
    the dynamic ToH. If you have not implemented that module, extend
    the most advanced coding layer that you have (for example, your
    `ToH_MDCT_coding.py`, or `ToH_WPT_coding.py`), and use the static ToH. In
    any case, this must be transparent to the user of InterCom, who should not
    need to specify which ToH is used. Following the InterCom conventions,
    define two classes: `PDI`, which does not need to add anything to its parent
    class (the PDI is only computed when the statistics are shown), and
    `PDI__verbose`, which computes and shows the PDI.

2. The class `BR_Control_No__verbose` (in `BR_control_no.py`), from which
    all the coding layers inherit, already computes the RMSE and the SNR
    between each recorded chunk (A) and the corresponding played chunk
    (A^) in its method `compute()`, and shows them in each cycle. Use the
    same approach: override `compute()` to compute the PDI of each pair
    of chunks, and then call `super().compute()` to compute the RMSE
    and the SNR. Notice that `super().compute()` removes the chunks from
    the queues where they are stored (`self.original_chunks` for A and
    `self.received_chunks` for A^), and therefore, you must read them before
    calling it, without removing them (using `self.original_chunks[0]` and
    `self.received_chunks[0]`, if both queues are not empty; otherwise,
    do not compute the PDI for that chunk). The queues already pair
    each recorded chunk with the corresponding played chunk, so you do
    not need to align A and A^. Compute E with the same transform as
    the layer that you extend, but do not call its method `analyze()`:
    it stores the chunks in internal buffers, and calling it twice would
    corrupt the transmitted audio. Override also `cycle_feedback()`,
    `stats()`, `first_line()`, `second_line()`, `separator()`, `averages()`, and
    `print_final_averages()` to show the PDI (one value per channel) next
    to the RMSE and the SNR.

3. The recorded chunks (A) are NumPy arrays of `np.int16` samples, while the
    played chunks (A^) can be of a wider integer type (for example, `np.int32`
    in the layers that use `stereo_MST_coding_32.py`), although their values
    are in the same
    range. Both have shape `(frames_per_chunk, number_of_channels)` (by
    default, `minimal.args.number_of_channels` is 2). Convert them to
    floating point (for example, with `.astype(np.double)`, as `compute()`
    does) before computing powers. The sampling frequency, which is needed
    to know the frequency of each subband (and therefore, the ToH), is



    `minimal.args.frames_per_second`.

4. Notice that A and A^ correspond to the same audio only if InterCom sends
    the chunks to itself, which is the default behavior (the destination address
    is `localhost`). Use the parameter `-q` to control the quantization step
    size (and therefore, the distortion E), and the parameter `-f` to use an
    audio file instead of the microphone. Notice that `-f` is mandatory in your
    experiments, because `BR_Control_No__verbose` only calls `compute()`
    when the audio is read from a file (this also makes your experiments
    reproducible).

5. The computation of the PDI should not cause interruptions in the audio
    playback. If it is too slow to be computed in the audio callback, compute
    it in a separate thread or process.

#### 3.2 Notebook

Write the layer, explain it, and evaluate it in a notebook named `PDI.ipynb`. The
module `PDI.py` must be generated from one of the cells of the notebook, using the
magic command `%%writefile PDI.py`. The notebook should include, at
least:


1. A description of the perceptual model used (static or dynamic ToH,
    subband decomposition, and computation of the PDI).

2. The cell that writes `PDI.py`.

3. The results (shown by `--show_stats`) of running the layer with real audio
    (speech and music, using `-f`) and different quantization step sizes (`-q`).
    Notice that, even with the smallest quantization step size, A^ is not exactly
    A (the coefficients of the transforms are rounded and some layers, such
    as `ToH_WPT_coding.py`, use quantization step sizes larger than the one
    specified with `-q`), and therefore, properties 1 and 2 can only be checked
    approximately: with the smallest quantization step size, the PDI should
    be small, compared with the values obtained with larger quantization step
    sizes. It will not be exactly 0 because, where the ear is most sensitive
    (around 3.3 kHz), Pk≈0.3, and therefore, an error of only one unit is already
    considered audible.

4. A comparison between the PDI and the RMSE (both are shown
    by `--show_stats`) for different quantization step sizes (`-q`). Do both
    metrics evolve in the same way? Discuss the differences, listening to the
    reconstructed audio.

5. Rate/Distortion curves (bit-rate vs. PDI, using the bit-rate also shown
    by `--show_stats`) of the layer that you have extended, using different
    quantization step sizes.

6. Optionally, a comparison of your PDI with one of the reference tools listed
    in Section [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#resources) (for example, the ODG of PEAQ, or the MOS of ViSQOL),
    computing the correlation between both metrics for a set of reconstructions
    generated by InterCom (for this, you will need to store A and A^ in WAV
    files).

### 4 Resources

1. [Recommendation ITU-R BS.1387-2](https://www.itu.int/rec/R-REC-BS.1387/en)\[ [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XITU-R_BS1387)\]: the standard itself, freely
    downloadable (in PDF and Word formats, and in several languages,
    including Spanish). Annex 1 gives an overview of the method, and
    Annex 2 describes in detail (with pseudocode and constants) the ear
    models, the computation of the MOVs, and the neural network that
    outputs the ODG. Notice that the standard warns that its implementation
    may involve patented technology.

2. [Conformance test items of PEAQ](https://www.itu.int/rec/R-REC-BS.1387-1-200111-S/en): a compressed file (available on the page
    of ITU-R BS.1387-1) with 16 pairs of reference and test signals (stereo
    WAV files, sampled at 48 kHz, 16 bits/sample, and already aligned in
    time and level). Although it is called a “Zip file”, it is actually a RAR
    archive (use, for example, `unrar` or `7z` to extract it). Section 7 of Annex 2
    of BS.1387-2 \[ [4](https://tecnologias-multimedia.github.io/contents/perceptual_quality/#XITU-R_BS1387)\] provides the ODG of each pair, for both the Basic and
    the Advanced versions, when a listening level of 92 dB SPL is used. These
    items can be used to check that a PEAQ implementation (for example,
    GstPEAQ) works properly. Notice, however, that their copyright notice
    only permits using them for testing and evaluating measurement systems
    according to the PEAQ standard, and therefore, they should not be used
    for other purposes (such as evaluating your PDI).

3. [GstPEAQ](https://github.com/HSU-ANT/gstpeaq): an open-source implementation (in C, as a GStreamer plugin)
    of both the Basic and the Advanced versions of PEAQ, as described in
    ITU-R BS.1387-1 (the previous version of the standard, from 2001). It
    provides a command-line tool (`peaq [--advanced] ref.wav test.wav`)
    that outputs the ODG, in \[−4,0\], and that can be called from Python using
    `subprocess`. Notice that it assumes a playback level of 92 dB SPL by
    default.

4. [ViSQOL](https://github.com/google/visqol) (Virtual Speech Quality Objective Listener): developed by Google
    (in C++, with a Python API, and built with Bazel), it outputs a
    MOS-LQO (Mean Opinion Score – Listening Quality Objective), where 1 is
    the worst quality and 5 the best. It has two modes: an audio mode, which
    requires 48 kHz signals and whose maximum score is approximately 4.75, and
    a speech mode, which requires 16 kHz signals.

5. [PESQ (Perceptual Evaluation of Speech Quality)](https://pypi.org/project/pesq/): a Python wrapper of
    ITU-T P.862. It only works with speech, sampled at 8 kHz (narrow-band
    mode) or 16 kHz (narrow-band or wide-band modes), and outputs a
    MOS-LQO between approximately 1 and 4.5 (narrow-band) or 4.6 (wide-band).
    Notice that, although the wrapper is distributed under the MIT license, it
    includes the ITU-T reference C code, whose intellectual property belongs
    to Psytechnics and OPTICOM. This code can be used to understand
    the PESQ algorithm and to evaluate its performance, but it cannot be
    modified, adapted, distributed, or used commercially.

6. [librosa](https://librosa.org/): it is not a quality metric, but a library for audio analysis that
    can help you to build your own PDI. For example, `stft` and `power_to_db`
    compute spectrograms in dB, `perceptual_weighting` applies a frequency
    weighting curve (A, B, C, or D) to a power spectrogram, `hz_to_mel`
    converts frequencies to the (perceptual) Mel scale, and `resample` can be
    used to convert the signals to 48 kHz before using PEAQ or ViSQOL.
    Notice, however, that these weighting curves do not model masking (they
    do not depend on A), and that they are much smoother than the ToH at
    high frequencies (for example, the A-weighting at 16 kHz is only ≈8 dB
    lower than at 3.5 kHz, while the ToH is ≈70 dB higher). Notice also that
    `librosa` does not provide the Bark scale.

Notice that the outputs of these tools are not directly comparable with the PDI: in
the PDI, 0 means maximum quality and there is no upper bound, while in the ODG
and the MOS, the higher the value, the better the quality. Therefore, a negative
correlation between them and the PDI should be expected. Notice also that, when A=A^,
the ODG of PEAQ is not necessarily exactly 0.


 \[1\]M. Bosi and R.E. Goldberd. [Introduction to Digital Audio Coding and\
 Standards](http://www.pce-fet.com/common/library/books/34/1314_[Marina_Bosi,__Richard_E._Goldberg__(auth.)]_Intro(b-ok.org).pdf). Kluwer Academic Publishers, 2003.

 \[2\]K. Brandenburg. Evaluation of quality for audio encoding at low bit rates.
 In 82nd Audio Engineering Society Convention, London, United Kingdom,
 1987\. Preprint 2433.

 \[3\]V. González-Ruiz. [The Human Auditory System](https://vicente-gonzalez-ruiz.github.io/human_auditory_system/). Online.

 \[4\]ITU-R. [Recommendation ITU-R BS.1387-2: Method for Objective\
 \
\
 \
 Measurements of Perceived Audio Quality](https://www.itu.int/rec/R-REC-BS.1387/en). International Telecommunication
 Union, Radiocommunication Sector, May 2023.

 \[5\]T. Thiede, W.C. Treurniet, R. Bitto,
 C. Schmidmer, T. Sporer, J.G. Beerends, C. Colomes, M. Keyhl, G. Stoll,
 K. Brandenburg, and B. Feiten. [PEAQ – The ITU Standard for Objective\
 Measurement of Perceived Audio Quality](https://publica.fraunhofer.de/handle/publica/196639). Journal of the Audio Engineering
 Society, 48:3–29, 2000.

 \[6\]Wikipedia, The Free Encyclopedia. [Auditory Masking: Temporal Masking](https://en.wikipedia.org/wiki/Auditory_masking#Temporal_masking).
 Online.