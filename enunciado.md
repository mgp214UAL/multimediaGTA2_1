# [Transform Coding](https://en.wikipedia.org/wiki/Transform_coding) for [Redundancy](https://en.wikipedia.org/wiki/Data_redundancy) Removal

[Vicente González Ruiz](https://vicente-gonzalez-ruiz.github.io/)& [Savíns Puertas Martín](https://hpca.ual.es/~savins/)

November 25, 2026

### Contents

1 [Spatial (stereo) decorrelation with the MST (Mid/Side Transform)](https://tecnologias-multimedia.github.io/contents/transform_coding/#spatial-stereo-decorrelation-with-the-mst-midside-transform)

1.1 [Analysis transform](https://tecnologias-multimedia.github.io/contents/transform_coding/#analysis-transform)

1.2 [Synthesis transform](https://tecnologias-multimedia.github.io/contents/transform_coding/#synthesis-transform)

1.3 [Orthogonality of the transform](https://tecnologias-multimedia.github.io/contents/transform_coding/#orthogonality-of-the-transform)

1.4 [Quantization of the subbands](https://tecnologias-multimedia.github.io/contents/transform_coding/#quantization-of-the-subbands)

2 [Temporal decorrelation using the DWT (Discrete Wavelet Transform)](https://tecnologias-multimedia.github.io/contents/transform_coding/#temporal-decorrelation-using-the-dwt-discrete-wavelet-transform)

2.1 [About temporal redundancy in audio](https://tecnologias-multimedia.github.io/contents/transform_coding/#about-temporal-redundancy-in-audio)

2.2 [Subband Coding](https://tecnologias-multimedia.github.io/contents/transform_coding/#subband-coding)

2.3 [Multichannel filter banks and psychoacoustic frequency resolution](https://tecnologias-multimedia.github.io/contents/transform_coding/#multichannel-filter-banks-and-psychoacoustic-frequency-resolution)

2.4 [The Discrete Wavelet Transform](https://tecnologias-multimedia.github.io/contents/transform_coding/#the-discrete-wavelet-transform)

2.5 [Implementation of the DWT](https://tecnologias-multimedia.github.io/contents/transform_coding/#implementation-of-the-dwt)

2.6 [Example of a DWT using the MST filters](https://tecnologias-multimedia.github.io/contents/transform_coding/#example-of-a-dwt-using-the-mst-filters)

2.7 [Wavelets and filter banks](https://tecnologias-multimedia.github.io/contents/transform_coding/#wavelets-and-filter-banks)

2.8 [Example of a DWT using “high”-order filters](https://tecnologias-multimedia.github.io/contents/transform_coding/#example-of-a-dwt-using-highorder-filters)

2.9 [Quantization of the DWT subbands](https://tecnologias-multimedia.github.io/contents/transform_coding/#quantization-of-the-dwt-subbands)

3 [Wavelet Packets Transform (WPT)](https://tecnologias-multimedia.github.io/contents/transform_coding/#wavelet-packets-transform-wpt)

4 [Overlapped block transforms](https://tecnologias-multimedia.github.io/contents/transform_coding/#httpsenwikipediaorgwikilappedtransformoverlapped-block-transforms)

5 [Reducing the data overhead](https://tecnologias-multimedia.github.io/contents/transform_coding/#reducing-the-data-overhead)

6 [Modified Discrete Cosine Transform (MDCT)](https://tecnologias-multimedia.github.io/contents/transform_coding/#modified-discrete-cosine-transform-mdct)

6.1 [Overlapping](https://tecnologias-multimedia.github.io/contents/transform_coding/#overlapping)

6.2 [Windowing functions](https://tecnologias-multimedia.github.io/contents/transform_coding/#windowing-functions)

7 [Deliverables](https://tecnologias-multimedia.github.io/contents/transform_coding/#deliverables)

8 [Resources](https://tecnologias-multimedia.github.io/contents/transform_coding/#resources)

### 1 Spatial (stereo) decorrelation with the MST (Mid/Side Transform)

#### 1.1 Analysis transform

InterCom transmits a [stereo](https://en.wikipedia.org/wiki/Stereophonic_sound) (two channels) [PCM signal](https://en.wikipedia.org/wiki/Pulse-code_modulation). In most cases, the channels are [highly\\
correlated](https://en.wikipedia.org/wiki/Binaural_recording) [1](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn1x0),
which means that we can find a more efficient representation. To perform this
inter-channel [decorrelation](https://en.wikipedia.org/wiki/Decorrelation)\[ [4](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xthinkstats)\] we can use the [linear transform](https://en.wikipedia.org/wiki/Linear_map)\[ [8](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xstrang4linear)\]

(1)w=Kx=\[K0K1\]x=\[111−1\]x,

that can also be written as

(2)\[w0w1\]=\[111−1\]\[x0x1\],

where x∈Z2 is a stereo frame, K is the forward (or analysis) transform matrix,
and w=\[w0w1\]T (where for this transform, w∈Z2) is the corresponding [decomposition](https://en.wikipedia.org/wiki/Discrete_wavelet_transform). In
this particular transform, the decomposition has two [subbands](https://en.wikipedia.org/wiki/Sub-band_coding) w0 and w1, and
each subband has only one [coefficient](https://web.stanford.edu/class/ee398a/handouts/lectures/07-TransformCoding.pdf) per frame. Notice that x∈Z2 is a vector
space[2](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn2x0)
if we consider also the required operations.

The proposed matrix K corresponds to the transform used in [Mid/Side (M/S)\\
stereo coding](https://en.wikipedia.org/wiki/Joint_encoding#M/S_stereo_coding)\[ [2](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xbosi2003intro)\] that we will call MST (Mid/Side Transform). The MST is similar to
the 2×2 KLT [(Karhunen-Loève Transform)](https://en.wikipedia.org/wiki/Kosambi%E2%80%93Karhunen%E2%80%93Lo%C3%A8ve_theorem), the [Haar Transform](http://wavelets.pybytes.com/wavelet/haar/), and the 2×2 [Discrete\\
Walsh-Hadamard Transform](https://en.wikipedia.org/wiki/Hadamard_transform)\[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction), [10](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xvetterli1995wavelets)\].

In general (for all linear transforms), Eqs. (1)
and (2) can also be expressed as

(3)wu=∑iKu,ixi,

where Ku,i denotes the i -th element of the u-th row of the matrix K.

A major difference between the transformed data w and the original data x is that
the characteristics of the elements of w are determined by their position within the
decomposition w\[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\]. Thus, as a consequence of how the matrix has been defined, the
subband w0 represents (very roughly) the low frequencies of (the sequence) x, and w1 the
high frequencies. Therefore, the values of K0 (the row 0 of K) describe a [low-pass filter](https://en.wikipedia.org/wiki/Low-pass_filter),
the values of K1 describe a [high-pass filter](https://en.wikipedia.org/wiki/High-pass_filter), and K represents the [filters](https://en.wikipedia.org/wiki/Digital_filter) of a [filter bank\\
(FB)](https://en.wikipedia.org/wiki/Filter_bank) with two filters. This can also be seen in the notebook [A RD-comparison of\\
“Stereo” Transforms](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/stereo_transforms_RD.ipynb).


#### 1.2 Synthesis transform

The inverse (or synthesis) transform

(4)x=K−1w

can be deduced from Eq. (1), where we
have that

(5)w0=x0+x1w1=x0−x1.

By solving x0 (adding) and x1 (subtracting) in these equations, we obtain that

(6)x0=12(w0+w1)x1=12(w0−w1),

that in matrix form becomes

(7)\[x0x1\]=12\[111−1\]\[w0w1\].

Therefore,

(8)x=K−1w=12KTw=12Kw=12\[111−1\]w=\[121212−12\]w.

#### 1.3 Orthogonality of the transform

As can be seen (if we ignore the 12 scale factor), the inverse transform is the
transpose of the forward transform (K−1=KT). This is a characteristic of all [orthogonal\\
transforms](https://en.wikipedia.org/wiki/Orthogonal_transformation)\[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\]. For the MST, specifically, it also holds that KT=K because K is
[symmetric](https://en.wikipedia.org/wiki/Symmetric_matrix).

In addition to verify that K−1=KT, K is orthogonal if the [inner\\
product](https://en.wikipedia.org/wiki/Inner_product_space) [3](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn3x0) of
the filters[4](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn4x0)
of K is 0 between the different filters (rows of the
matrix)[5](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn5x0).
In our case K0=\[11\]  and K1=\[1−1\] , and as we can see

(9)⟨K0,K1⟩=⟨\[11\],\[1−1\]⟩=\[11\]⋅\[1−1\]=1×1+1×(−1)=0,

which means that the filters K0 and K1 are linearly
independent[6](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn6x0).

Notice also that

(10)wi=⟨x,Ki⟩,

which basically means[7](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn7x0)
that wi is proportional to the similarity between the input signal x and the [coefficients](https://en.wikipedia.org/wiki/Finite_impulse_response) of
the filter Ki. These [slides](https://cseweb.ucsd.edu/classes/fa17/cse166-a/lec13.pdf) can help you with this key idea.

Orthogonality is important in compression applications because
the [statistical correlation](https://en.wikipedia.org/wiki/Correlation_and_dependence) between the subbands is minimal, and the
contributions of the subbands to the reconstruction of the original signal x are
independent[8](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn8x0).
Another interesting property satisfied by many famous transforms (such as the
[Fourier Transform](https://en.wikipedia.org/wiki/Fourier_transform)) is also [orthonormality](https://en.wikipedia.org/wiki/Orthonormality), which means that the transform is [energy](https://en.wikipedia.org/wiki/Energy_(signal_processing))
preserving \[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\] (or that the [Parseval’s theorem](https://en.wikipedia.org/wiki/Parseval%27s_theorem) is satisfied, in both, the analysis and
the synthesis transform).

The MST is not orthonormal, because

(11)∑iwi2=(x0+x1)2+(x0−x1)2=(x02+2x0x1+x12)+(x02−2x0x1+x12)=2(x02+x12)=2∑ixi2.

For this reason, we must divide the synthesized samples by 2 (see
Eq. (8)). On the contrary, we would get 2x as
the reconstructed signal instead of x.





#### 1.4 Quantization of the subbands

Ideally, the QSS (Quantization Step Size) Δi used for a subband wi must operate in the
RD curve fi with the same slope as the rest of the subbands \[ [11](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xvetterli2014foundations), [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\] (this is the same
as saying that we must satisfy f0′(x)=f1′(x), where f′ denotes the derivative of f, the RD curve). The
main drawback of this approach is that the finding of fi is computationally intensive
(we must analyze, quantize, compress, decompress, dequantize, synthesize, and
compute the distortion of the data for a sufficiently high number of quantization
steps, in order to determine a good bit-rate x), and usually we cannot do that in real
time.[9](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn9x0)
Notice that we can use this optimal quantization scheme because the subbands are
indepent one of the other, and this is true because the MST is orthogonal.

For this reason, in the notebook [A RD-comparison of “Stereo” Transforms](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/stereo_transforms_RD.ipynb) we explore
a different solution based on the idea that the contribution (in terms of energy) of the
subbands to the reconstruction of the signal x should be proportional to the [gain](https://en.wikipedia.org/wiki/Filter_(signal_processing)) of each
synthesis[10](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn10x0)
filter of K−1 (recall that we work with orthogonal transforms and, therefore, the
contributions of the subbands are independent). Thus, if the filters had different
gains, the QSSs should consider this fact using a smaller QSS where the gain is
higher.[11](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn11x0)

By definition, the contribution of the subband wi to the reconstruction of the frame is proportional
to the [L2 norm](https://en.wikipedia.org/wiki/Lp_space) [12](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn12x0)
(or the “squared” norm) of the (synthesis) filter Ki−1. Thus

(12)‖K0−1‖2:=⟨\[1212\],\[1212\]⟩=\[1212\]⋅\[1212\]=12,‖K1−1‖2:=⟨\[12−12\],\[12−12\]⟩=\[12−12\]⋅\[12−12\]=12,

resulting in the fact that both subbands w1 and w2 have the same gain (1/2). This result
tells us that both subbands could use the same quantization step size (Δ0=Δ1). In the
notebook [A RD-comparison of "Stereo" Transforms](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/stereo_transforms_RD.ipynb) there is some evidence of
this.

Unfortunately, most of the transforms are not implemented using matrix-vector
operations, but using [faster algorithms](https://en.wikipedia.org/wiki/Fast_Fourier_transform) based on a lattice of [computational bufferflies](https://en.wikipedia.org/wiki/Butterfly_diagram)
or filter [convolutions](https://en.wikipedia.org/wiki/Filter_(signal_processing)) (and therefore, we do not know K). Fortunately, we can
determine Ki−1 (and therefore, K) by simply computing the inverse transform of the
decomposition \[0⋯010⋯0\]T, where the 1 value is in the position i (only the subband wi=1, the rest are
“zeroed”).[13](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn13x0)
In our example, we get that

(13)K0−1=12\[111−1\]\[10\]=12\[11\],K1−1=12\[111−1\]\[01\]=12\[1−1\].

As a final remark, we could also consider that any alternative other than Δ0=Δ1 will
affect to the quality and the spatial perception of the audio in a different degree. The
notebook [A RD-comparison of "Stereo" Transforms](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/stereo_transforms_RD.ipynb) gives more information about
this.





### 2 Temporal decorrelation using the DWT (Discrete Wavelet Transform)

#### 2.1 About temporal redundancy in audio

After exploiting spatial (stereo) redundancy, the next natural step in the development of
InterCom is to remove the temporal redundancy that can be found inside of each
subband[14](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn14x0).
As it can be seen in the notebook [Audio Viewer](https://github.com/Tecnologias-multimedia/intercom/blob/master/tools/audio_viewer.ipynb), most audio signals show “patterns”
of samples that neighboring audio samples usually show similar amplitude value.
Another clear source of temporal redundancy is that, locally, tend to repeat
themselves.

There are several techniques that can be used to remove the temporal redundancy
of a sequence of audio. A straightforward one is [Differential Pulse Code Modulation\\
(DPCM) \[](https://en.wikipedia.org/wiki/Differential_pulse-code_modulation) [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\]. However, there are more efficient decorrelation algorithms based on
[Transform Coding](https://en.wikipedia.org/wiki/Transform_coding), such as the one previously described.

As it has been explained before, Transform Coding is based on the idea that we
can decompose the input signal into a set of subbands, and if the filters used are
appropriate to remove the (in this case, temporal) redundancy, we can achieve a high
[Transform Coding Gain](https://web.stanford.edu/class/ee398a/handouts/lectures/07-TransformCoding.pdf)\[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\], accumulating most of the signal energy (and presumably
most of the information) in a small number of subbands. When this happens,
the quantization of the subbands will basically remove the least significant
information (usually [electronic noise](https://en.wikipedia.org/wiki/Noise_(electronics))), allowing better compression ratios
than those in which we apply the same quantization process to the original
samples.[15](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn15x0)

#### 2.2 Subband Coding

[Subband Coding](https://en.wikipedia.org/wiki/Sub-band_coding) [16](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn16x0)
is a particular case of Transform Coding where the rows of the transform matrix are the
coefficients[17](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn17x0)
of digital filters that are used without splitting the signal into blocks of samples. In
this context, our analysis transform matrix K (see the Section [1.1](https://tecnologias-multimedia.github.io/contents/transform_coding/#analysis-transform)) represents the
coefficients of a 2-channels analysis [Filter Bank (FB)](https://en.wikipedia.org/wiki/Filter_bank)\[ [10](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xvetterli1995wavelets)\], and the forward transform
is in fact “decomposing” x into two subbands w0 and w1 (see the Figure [1](https://tecnologias-multimedia.github.io/contents/transform_coding/#a-2channels-prfb-perfect-reconstruction-filter-bank), and the
notebook [A Perfect Reconstruction Filter Bank (PRFB)](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/PRFB.ipynb)). On the other hand, the
synthesis transform matrix K−1 denotes the coefficients of the corresponding synthesis
FB that allows to recover x from {wi} (notice that in the figure, x=li, w0=li+1, w1=hi+1, ϕ~=K0, ψ~=K1, ϕ=K0−1, and
ψ=K1−1).

![](https://tecnologias-multimedia.github.io/contents/transform_coding/graphics/PRFB.svg)

Figure 1: A 2-channels PRFB (Perfect Reconstruction Filter Bank).

Let us suppose now that the analysis filters (represented by the coefficients
of) K0 and K1 are applied to the input signal x (now a sequence of N samples)
using a [convolution](https://en.wikipedia.org/wiki/Kernel_(image_processing)) (without splitting x into blocks as happens in “pure”
Transform Coding). Let us also suppose (as happens in the MST) that
K0 is a low-pass filter and K1 is a high-pass filter, and that the [frequency\\
response](https://en.wikipedia.org/wiki/Filter_(signal_processing)) [18](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn18x0)
of both filters [are one the inverse of the other](https://en.wikipedia.org/wiki/Filter_bank#Perfect_reconstruction_filter_banks). Under these assumptions, the
complete (analysis/synthesis) transform is named a (2-channels) [Perfect\\
Reconstruction Filter Bank (PRFB)](https://en.wikipedia.org/wiki/Filter_bank#Perfect_reconstruction_filter_banks), and x can be recovered (perfectly) from a
subsampled version (in this case [downsampling](https://en.wikipedia.org/wiki/Downsampling_(signal_processing)) by 2 because we have two channels in
the FB) of w0 and w1 (see the notebook [A Perfect Reconstruction Filter Bank\\
(PRFB)](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/PRFB.ipynb)).[19](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn19x0)
To achieve this, the [frequency response](https://en.wikipedia.org/wiki/Filter_(signal_processing)) of K0 must be equal to the mirrored frequency response
of K1, and obviously both filters must have the same [bandwidth](https://en.wikipedia.org/wiki/Bandwidth_(signal_processing))\[ [7](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsayood2017introduction)\]. In this situation, in
which K0 and K1 are mirror filters, we say that they form a [Quadrature Mirror Filters (QMF)\\
Bank](https://en.wikipedia.org/wiki/Quadrature_mirror_filter) [20](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn20x0).
Notice that the downsamplers (↓2) expand the spectrum of the input in a factor of two,
but do not modify its shape, and the upsamplers (↑2) compress the spectrum of the
input in a factor of two.


#### 2.3 Multichannel filter banks and psychoacoustic frequency resolution

Using the suitable filters, it is possible to build M-channels
PRFBs.[21](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn21x0)
These filters can analyze (and synthesize) the signal x, decomposing it in ( [almost for\\
sure](https://en.wikipedia.org/wiki/Low-pass_filter#Ideal_and_real_filters)) overlaping frequency subbands with different bandwidth. The question here is
to know how many filters should be used and what [pass-band](https://en.wikipedia.org/wiki/Band-pass_filter) width should
they have. At this design point, we must also consider that the accuracy of
the [human perception of the sound](https://en.wikipedia.org/wiki/Psychoacoustics) depends on the frequency (as can be
checked[22](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn22x0)
with the notebook [Tonal Generator](https://github.com/Tecnologias-multimedia/InterCom/blob/master/tools/tonal_generator.ipynb)) we are more sensitive
to frequency variations when the frequency of the sound is
low[23](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn23x0).
This fact is related to the way in which the [critical bands](https://en.wikipedia.org/wiki/Critical_band) are distributed in [the Bark\\
Scale](https://en.wikipedia.org/wiki/Bark_scale).


#### 2.4 The Discrete Wavelet Transform

As can be seen, the Bark Scale divides the audible spectrum into 24 subbands of (a
priori) “whimsical” bandwidths. However, it is clear that a [dyadic partition of the\\
\\
\\
\\
audible spectrum](https://en.wikipedia.org/wiki/Octave_band) fits better than [a lineal partition](https://en.wikipedia.org/wiki/Wavelet_transform#Principle). Considering this reason, from all
the families of transforms designed to date, the most suitable one, from a
frequency partitioning point of view, is the Discrete Wavelet Transform
(DWT).

The DWT has also other interesting features:


1. It is [fast](https://en.wikipedia.org/wiki/Discrete_wavelet_transform#Time_complexity) (O(N), where N is the number of “transformed” samples).

2. It can represent efficienty [transient](https://en.wikipedia.org/wiki/Transient_(oscillation)) signals, which can occur frequently in
    audio.

3. Although we are not going to take advantage of the following characteristic
    (for now), one of the most interesting features of the DWT is that it can
    used to find a [multiresolution representation](https://en.wikipedia.org/wiki/Multiresolution_analysis) of the signal.

#### 2.5 Implementation of the DWT

The DWT can be implemented in different ways:

1. Defining the transform matrix K (see these [slides](https://cseweb.ucsd.edu/classes/fa17/cse166-a/lec13.pdf)) and computing
    matrix-vector multiplications, which requires a calculation time
    proportional to O(N2). However, the main problem of this type of
    implementation is generated by the amount of memory that K requires,
    which is proportional to N2.

2. [Cascading PRFBs](https://en.wikipedia.org/wiki/Discrete_wavelet_transform#Cascading_and_filter_banks) (see the Figure [2](https://tecnologias-multimedia.github.io/contents/transform_coding/#a-dyadic-2levels-cascade-of-prfbs-dwt)). Considering that the [convolution](https://en.wikipedia.org/wiki/Convolution) is
    a O(Nlog2⁡N) operation (if it is [implemented in the frequency domain](https://en.wikipedia.org/wiki/Convolution_theorem)), and that the
    number of levels in the cascade is generally small (5, for example), this



    implementation is faster than the based on matrix-vector arithmetic. And
    most importantly, we do not need to store K, but only the coefficients of the
    different filters that are required (which are applied to different subbands
    of the signal).[24](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn24x0)


   ![](https://tecnologias-multimedia.github.io/contents/transform_coding/graphics/cascade.svg)

   Figure 2: A dyadic 2-levels cascade of PRFBs (DWT).
3. Using [lifting](https://en.wikipedia.org/wiki/Lifting_scheme)\[ [9](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsweldens1997building)\], which provides an additional speed-up factor of 2 compared
    to the FB implementation. DWTs implemented with lifting do not
    need to downsample and upsample the subbands, an operation that is
    wasting the calculus of half of the wavelet coefficients at each level of the
    cascade.


#### 2.6 Example of a DWT using the MST filters

In order to clarify the concepts introduced above, let us build a DWT using the MST
filters and lifting.

1. Lifting is based on the concept of dyadic [multiresolution analysis](https://en.wikipedia.org/wiki/Multiresolution_analysis), and also
    related to the so called [polyphase representation](https://en.wikipedia.org/wiki/Polyphase_matrix) of signals. To do that, we can
    rewrite the MST filter equations (our K0 and K1 filters in the previous section) as


   (14)li1=x2i+x2i+1hi1=x2i+1−x2i,

   where the l-th subband wl={wil\|0≤i≤2n−l}, being 2n=N the number of samples in x, and where, by
    definition, l0=x, is the original resolution level of the signal. The subbands l1 and h1
    computed by Eq. (14) are the same than the downsampled (also
    refered as decimated) subbands computed by the corresponding 1-level PRFB,
    and we say, therefore, that Eq. (14) computes the 1-level (critically
    sampled) DWT.


   Based on the 1-level DWT, we define the 2-levels DWT as

   (15)li2=l2i1+l2i+11hi2=l2i+11−l2i1,

   that, as we can see, uses as input the output of Eq. (14).


   In general, for a l-levels DWT, we use

   (16)lil=l2il−1+l2i+1l−1hil=l2i+1l−1−l2il−1.

   The l-levels DWT splits the signal spectrum into l+1 subbands. If l=n, where N=2n, we have
    the spectrum partition (decomposition)

   \|l0l\|h0l\|h0l−1h1l−1\|h0l−2h1l−2h2l−2h3l−2\|⋯\|h01h11⋯h2n−1−11\|,

   holding[25](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn25x0)
    that

   (17)1+∑j=1l2j−1=2n,

   i.e., the number of DWT coefficients is also N.


2. All DWTs perform a number of lifting steps, each one with 2 (sub)steps:



   1. A predict step, which computes the h subbands as a prediction error (that
       should be minimized if we want to obtain a good transform coding gain)
       between the even samples (usually, the values used to predict) and the odd
       samples (usually, the values predicted). For the MST filters, we have (see
       Eq. (16)) that

      (18)hil=l2i+1l−1−l2il−1.

   2. An update step, which computes the l subband considering (only) the
       even samples and the prediction errors. For the MST, we have that (see
       also Eq. (16))

      (19)lil=2l2il−1+hil.


Notice that these steps are invertible:

(20)l2il−1=12(lil−hil)l2i+1l−1=l2il−1+hil,

i.e., we can recover the signal samples from the coefficients.

#### 2.7 Wavelets and filter banks

In the context of the wavelet theory \[ [3](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xburrus2013wavelets)\], the response of the low-pass analysis filter (K0 in MST) to
the [unit impulse](https://en.wikipedia.org/?title=Unit_impulse&redirect=no) [26](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn26x0),
usually denoted by ϕ~, is known as scaling function, and the response of the analysis
high-pass filter (K1) is known as the wavelet function (ψ~), the response of the low-pass
filter synthesis (K0−1) is denoted by ϕ, and the synthesis high-pass filter (K1−1) is represented by
ψ, which are the dual scaling and wavelet functions (see the notebook [Explore wavelet\\
filters](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/explore_wavelet_filters.ipynb)).

For all the orthogonal DWTs, it holds that ϕ~⊥ψ~, the frequency response of ϕ~ is equal to the
mirror[27](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn27x0) of
frequency response of ϕ, and the frequency response of ψ~ is equal to the mirror of the frequency
of of ψ. Another important characteristic of orthogonal DWTs is that the filters cannot be
[symmetric](https://en.wikipedia.org/wiki/Symmetry).[28](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn28x0)

#### 2.8 Example of a DWT using “high”-order filters

The previous MST-based DWT is similar to other transforms such as the [Haar\\
transform](https://en.wikipedia.org/wiki/Haar_wavelet), in which we use a 1-order predictor to remove redundancy. Let us extend
the idea of lifting to a prediction of order two. For that, we define the predict step as

(21)hil=l2i+1l−1−12(l2il−1+l2i+2l−1)

and the update step as

(22)lil=l2il−1+14(hi−1l+hil),

where the factor 1/4 is used to preserve the energy \[ [9](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xsweldens1997building)\]. This transform
is known as the [biorthogonal](https://en.wikipedia.org/wiki/Biorthogonal_wavelet) (2,2) of Cohen-Daubechies-Feauveau.
Biorthogonal[29](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn29x0)
filters can be [easely recognized](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/explore_wavelet_filters.ipynb) because they are always
symmetric.[30](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn30x0)
When the PRFB filters are biorthogonal, they only satisfy ψ⊥ϕ~ and ϕ⊥ψ~, but the filters can
be symmetric.

This linear transform is also invertible by simply reversing the steps:

(23)l2il−1=lil−14(hi−1l+hil)l2i+1l−1=hil+12(l2il−1+l2i+2l−1).

#### 2.9 Quantization of the DWT subbands

The same theory developed for the quantization of the MST subbands (see
Section [1.4](https://tecnologias-multimedia.github.io/contents/transform_coding/#quantization-of-the-subbands) is applicable here: we should select the different quantization step sizes
depending on the slope generated in the rate/distortion curve (see [A RD-comparison\\
of DWTs](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/DWT_RD.ipynb)). In the practice, when the dynamic range of the DWT coefficients depends
on the gain of the synthesis filters (as occurs with PyWavelets), a constant QSS



strategy, where

(24)Δ0=Δifori=1,⋯,l+1

usually works fine.


### 3 Wavelet Packets Transform (WPT)

The WPT (see Fig. [3](https://tecnologias-multimedia.github.io/contents/transform_coding/#a-2levels-wpt)) is an extension of the DWT where the PRFB are applied
also to the high frequency subbands, generating a linear partitioning of the
spectrum. If l is the number of levels, the number of subbands is, in this case,
2l.

![](https://tecnologias-multimedia.github.io/contents/transform_coding/graphics/WPT.svg)

Figure 3: A 2-levels WPT.

### 4 [Overlapped block transforms](https://en.wikipedia.org/wiki/Lapped_transform)

Transform Coding implies splitting the signal into blocks of data (chunks) and
computing the transform of each chunk. When the output coefficients are quantized,
it is possible that significant (and unpleasant) distortions may appear in the border
frames of the chunks (see Fig. [4](https://tecnologias-multimedia.github.io/contents/transform_coding/#on-the-topleft-three-consecutive-chunks-of-a-real-mono-audio-sequence-on-the-topright-the-reconstruction-of-the-chunks-without-overlapping-on-the-bottomleft-the-extended-central-chunk-on-the-bottomright-the-reconstruction-of-the-extended-chunk-see-the-notebook-httpsgithubcomtecnologiasmultimediatecnologiasmultimediagithubioblobmastercontentstransformcodingquantizationdwtipynbquantization-in-the-dwt-domain-remember-that-only-the-orange-samples-of-the-extended-chunk-will-be-used-to-reconstruct-the-original-signal)). This is a consequence of the prediction step
computed by the DWT in the limits of the chunks (where we need the samples of the
adjacent chunks), generating different predictions at the beginning and the end of the
adjacent chunks.

|     |     |
| --- | --- |
| ![](https://tecnologias-multimedia.github.io/contents/transform_coding/3_chunks.svg) | ![](https://tecnologias-multimedia.github.io/contents/transform_coding/without.svg) |
| ![](https://tecnologias-multimedia.github.io/contents/transform_coding/extended.svg) | ![](https://tecnologias-multimedia.github.io/contents/transform_coding/reconstructed.svg) |

Figure 4: On the top-left, three consecutive chunks of a real mono audio
sequence. On the top-right, the reconstruction of the chunks without
overlapping. On the bottom-left, the extended central chunk. On the
bottom-right, the reconstruction of the extended chunk. See the notebook
[Quantization in the DWT domain](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/quantization_DWT.ipynb). Remember that only the orange samples of
the extended chunk will be used to reconstruct the original signal!

One solution to avoid signal discontinuities between chunks is to overlap the
content of the blocks of data processed by the DWT. Thus, the current (i-th)
“chunk” uses also the last frames of the previous ((i−1)-th) chunk and the first
frames of the next ((i+1)-th) chunk to compute the transform of the current
extended (i-th) chunk (see the Fig. [5](https://tecnologias-multimedia.github.io/contents/transform_coding/#structure-in-the-dwt-domain-of-an-extended-chunk-for-l2-upper-subfigure-without-chunk-extension-o-is-the-number-of-overlapped-samples-between-adjacent-chunks-ci1o-represents-the-last-o-samples-of-chunk-ci1-and-ci1o-the-first-o-samples-of-the-chunk-ci1)). This has been described in the following
algorithm:


#### Encoder:

1. C−1←0, a zero chunk.

2. Input C0.

3. For i∈{0,1,⋯}:

   1. Input Ci+1.

   2. Build the extended chunk E=Ci−1\[−o:\]\|Ci\|Ci+1\[:o\], where ⋅\|⋅ denotes the concatenation of
       chunks, o is the overlapped area size in samples Ci−1\[−o:\] the last o samples of
       chunk Ci−1, and Ci+1\[:o\] are the first o samples of the chunk Ci+1.

   3. Compute the decomposition Di←DWTl(E), where l is the number of levels of the
       DWT (l=2 in Fig. [5](https://tecnologias-multimedia.github.io/contents/transform_coding/#structure-in-the-dwt-domain-of-an-extended-chunk-for-l2-upper-subfigure-without-chunk-extension-o-is-the-number-of-overlapped-samples-between-adjacent-chunks-ci1o-represents-the-last-o-samples-of-chunk-ci1-and-ci1o-the-first-o-samples-of-the-chunk-ci1)).




   4. Output the decomposition Di.

   5. Ci−1←Ci (we can assign the pointers, not the contents).

   6. Ci←Ci+1.

Notice that we are following the [NumPy](https://numpy.org/doc/stable/reference/)\[ [1](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xnumpy), [5](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xharris2020array)\] [slicing](https://www.pythoninformer.com/python-libraries/numpy/index-and-slice/) notation.


#### Decoder:

1. For i∈{0,1,⋯}:

   1. Input decomposition Di.

   2. Compute extended chunk E←DWT−l(Di).

   3. Output chunk Ci=E\[o:−o\].

![](https://tecnologias-multimedia.github.io/contents/transform_coding/graphics/subbands.svg)

Figure 5: Structure in the DWT domain of an extended chunk for l=2 (upper
subfigure, without chunk extension). o is the number of overlapped samples
between adjacent chunks. Ci−1\[−o:\] represents the last o samples of chunk Ci−1, and Ci+1\[:o\] the first
o samples of the chunk Ci+1.

This idea has been implemented in the notebook [Overlapped DWT](https://github.com/Tecnologias-multimedia/Tecnologias-multimedia.github.io/blob/master/contents/transform_coding/overlapped_DWT_I.ipynb), and the
result can be seen in Fig. [4](https://tecnologias-multimedia.github.io/contents/transform_coding/#on-the-topleft-three-consecutive-chunks-of-a-real-mono-audio-sequence-on-the-topright-the-reconstruction-of-the-chunks-without-overlapping-on-the-bottomleft-the-extended-central-chunk-on-the-bottomright-the-reconstruction-of-the-extended-chunk-see-the-notebook-httpsgithubcomtecnologiasmultimediatecnologiasmultimediagithubioblobmastercontentstransformcodingquantizationdwtipynbquantization-in-the-dwt-domain-remember-that-only-the-orange-samples-of-the-extended-chunk-will-be-used-to-reconstruct-the-original-signal).


### 5 Reducing the data overhead

Unfortunately, the previous algorithm sends twice the DWT coefficients of the
overlapped areas (in Fig. [5](https://tecnologias-multimedia.github.io/contents/transform_coding/#structure-in-the-dwt-domain-of-an-extended-chunk-for-l2-upper-subfigure-without-chunk-extension-o-is-the-number-of-overlapped-samples-between-adjacent-chunks-ci1o-represents-the-last-o-samples-of-chunk-ci1-and-ci1o-the-first-o-samples-of-the-chunk-ci1), {Di.l2\[−o/4:\],Di.l2\[:o/4\],Di.h2\[−o/4:\],Di.h2\[:o/4\],Di.h1\[−o/2:\],Di.h1\[:o/2\]}). To avoid this waste of bandwidth, we can reuse the
received coefficients of the overlapped areas. This procedure has been described in
Fig. [6](https://tecnologias-multimedia.github.io/contents/transform_coding/#block-overlapping-in-the-dwt-domain-for-l2-only-the-shadded-coefficients-are-transmitted-notice-that-to-be-reconstructed-each-chunk-depends-on-some-coefficients-of-the-adjacent-blocks-only-some-dependencies-have-been-indicated), and, it as can be seen, the encoding algorithm is identical to the
previous one except that only the central (stereo) coefficients are sent. The rest
of the coefficients that are needed to compute the inverse transform are
extracted from the neighboring chunks (represented in the DWT domain).
Notice that now the number of sent coefficients is len(Ci), the number of samples in
Ci.

![](https://tecnologias-multimedia.github.io/contents/transform_coding/graphics/overlapping.svg)

Figure 6: Block overlapping in the DWT domain for l=2. Only the shadded
coefficients are transmitted. Notice that, to be reconstructed, each chunk
depends on some coefficients of the adjacent blocks (only some dependencies
have been indicated).

The codec can now be described by:


#### Encoder:

1. C−1←0, a zero chunk.

2. Input C0.

3. For i∈{0,1,⋯}:

   1. Input Ci+1.

   2. Build the extended chunk E=Ci−1\[−o:\]\|Ci\|Ci+1\[:o\].

   3. Compute the decomposition Di←DWTl(E).

   4. Output the decomposition subset {Di.ll\[o2l:−o2l\],Di.hl\[o2l:−o2l\],Di.hl−1\[o2l−1:−o2l−1\],⋯,Di.h1\[o21:−o21\]}.

   5. Ci−1←Ci.




   6. Ci←Ci+1.

#### Decoder (ignores overlapping):

This decoder ignores the adjacent chunks in the DWT domain, but notice that it uses
the right coefficients (those computed using overlapping chunks). This should provide
reconstructions of the chunks with a higher quality than in the previous decoding
algorithm.


1. For i∈{0,1,⋯}:

   1. Input the decomposition subset Di.

   2. Compute the chunk Ci←DWT−l(Di).

   3. Output Ci.

#### Decoder (uses overlapping):

Finally, this is the definitive decoder that minimizes the reconstruction error and
avoid the gliches at the borders of the chunks.

1. D−1←0.




2. Input decomposition D0.

3. For i∈{0,1,⋯}:

   1. Input decomposition Di+1.

   2. Build the extended decomposition Ei=Di−1.ll\[−o2l:\]\|Di.ll\|Di+1.ll\[:o2l\]\|Di−1.hl\[−o2l:\]\|Di.hl\|Di+1.hl\[:o2l\]\|⋯\|Di−1.h1\[−o21:\]\|Di.h1\|Di+1.h1\[:o21\].
   3. Compute the extended chunk Ci←DWT−l(Ei).

   4. Output Ci\[o:−o\].

   5. Di−1←Di.

   6. Di←Di+1.

### 6 Modified Discrete Cosine Transform (MDCT)

The MDCT is an overlapped transform where the basis functions (the filters of the
analysis matrix) are cosine function samplings of different frequencies. These
functions are defined by

(25)wk=∑n=02N−1cos⁡\[πN(n+12+N2)(k+12)\],

where N is the number of samples to transform.

The MDCT is orthogonal and therefore, the inverse transform only differs from
the forward one in a normalization coefficient of value 1/N.


#### 6.1 Overlapping

The MDCT is overlapped using a technique called Time-Domain Aliasing
Cancellation (TDAC). If the MDCT block length (chunk) is N, the transform actually
operates on 2N input samples and produces N output coefficients. Example for 2048
samples:




```
Block 1: [ 0 ---------------- 2047 ]
Block 2:         [ 1024 --------------- 3071 ]
```

The inverse transform input N coefficients and output 2N samples. The reconstructed
blocks are added overlapping 50% (N samples).


#### 6.2 Windowing functions

To minimize the spectral leakage[31](https://tecnologias-multimedia.github.io/contents/transform_coding/#fn31x0),
the blocks are multiplied by a window function.


### 7 Deliverables

Find the following RD curves:

1. Determine the RD curves for the MST: As we did in the previous
    milestone, generate the RD curves for a set of simulated transmission
    environments. Use the modules stereo\_MST\_coding{\_16\|\_32}.py. As
    you can see, they differs in how the transform has been implemented.
    Notice that you can use the `--minimal_quantization_step` parameter
    to generate the different points of the RD curves (it is not necessary to
    use a bit-rate control algorithm neither tc).

2. Determine the RD curves for
    a DWT \[ [6](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xlee2019pywavelets)\]: Rebuild the RD curves considering also the removal of the
    temporal decorrelation. Use `temporal_overlapped_DWT_coding.py` and
    the `--minimal_quantization_step` parameter to generate the different
    points of the RD curves. Try to minimize the RD curve playing with the
    number of levels and the wavelet name.




3. Determine the RD curves for the corresponding WPT \[ [6](https://tecnologias-multimedia.github.io/contents/transform_coding/#Xlee2019pywavelets)\]:
    Compare with `temporal_overlapped_WPT_coding.py`. Use always the
    same graph.

4. Determine the RD curves for the MDCT: Create a new
    module `temporal_MDCT_coding.py` written from a notebook called
    `temporal_MDCT_coding.ipynb`. Use in this module, as an option, at least
    one window function different to the rectangular window. Compare the
    MDCT in the R/D domain with the rest of transforms (MST, DWT, and
    WPT) over the same graphic, considering different window functions.


### 8 Resources

 \[1\]S. Berg et al. [The NumPy project](https://numpy.org/).

 \[2\]M. Bosi and R.E. Goldberd. [Introduction to Digital Audio Coding and\\
 Standards](http://www.pce-fet.com/common/library/books/34/1314_[Marina_Bosi,__Richard_E._Goldberg__(auth.)]_Intro(b-ok.org).pdf). Kluwer Academic Publishers, 2003.

 \[3\]C.S. Burrus, R. Gopinath, and H. Guo. [Wavelets and Wavelet Transforms](https://cnx.org/contents/EQurkhlI@6.9:ZcNjPhDo@15/Preface).
 Rice University, 2013.

 \[4\]A.B. Downey. [Think Stats Probability and Statistics for Programmers](https://greenteapress.com/thinkstats/thinkstats.pdf).
 O’Reilly, 2011.

 \[5\]C. R. Harris, K. J. Millman, S. J. van der Walt, R. Gommers,
 P. Virtanen, D. Cournapeau, E. Wieser, J. Taylor, S. Berg, N. J. Smith,
 et al. [Array programming with NumPy](https://www.nature.com/articles/s41586-020-2649-2). Nature, 585(7825):357–362, 2020.




 \[6\]G. Lee, R. Gommers, F. Waselewski, K. Wohlfahrt, and A. O’Leary.
 PyWavelets: A Python package for wavelet analysis. Journal of Open
 Source Software, 4(36):1237, 2019.

 \[7\]K. Sayood. [Introduction to Data Compression](http://rahilshaikh.weebly.com/uploads/1/1/6/3/11635894/data_compression.pdf) [(Slides)](https://people.cs.nctu.edu.tw/~cmliu/Courses/Compression/). Morgan
 Kaufmann, 2017.

 \[8\]G. Strang. [Linear Algebra and Its Applications](https://ia802906.us.archive.org/18/items/StrangG.LinearAlgebraAndItsApplications45881001/%5BStrang_G.%5D_Linear_algebra_and_its_applications%284%29%5B5881001%5D.pdf). Belmont, CA: Thomson,
 Brooks/Cole, 2006.

 \[9\]W. Sweldens and P. Schröder. [Building Your Own Wavelets at Home](http://www.mat.unimi.it/users/naldi/lifting.pdf).
 Wavelets in Computer Graphics, 1997.

 \[10\]M. Vetterli and J. Kovačević. [Wavelets and Subband Coding](http://waveletsandsubbandcoding.org/Repository/VetterliKovacevic95_Manuscript.pdf).
 Prentice-hall, 1995.

 \[11\]M. Vetterli, J. Kovačević, and V.K. Goyal. [Foundations of Signal\\
 Processing](http://www.fourierandwavelets.org/FSP_v1.1_2014.pdf). Cambridge University Press, 2014.