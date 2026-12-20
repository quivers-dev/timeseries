---
title: "Band amplitude in a regularly sampled series"
description: "Mean amplitude and fractional amplitude of slow fluctuations in a frequency band, as in ALFF and fALFF for resting-state fMRI."
---

In recordings made at rest, there are no events to regress on, and one property of interest is the strength of slow fluctuations. This module measures the amplitude of a series in a frequency band, along with the fraction that the band contributes to the amplitude at all frequencies ([Zou et al., 2008](https://doi.org/10.1016/j.jneumeth.2008.04.012)).

Let a series have $N$ samples at spacing $\Delta$, and let $X_k$ be the discrete Fourier transform of the series minus its mean. The positive frequencies are $f_k = k/(N\Delta)$ for $1 \leq k \leq \lfloor N/2 \rfloor$, with amplitudes

$$a_k = \begin{cases} |X_k|/N & k = N/2\\ 2|X_k|/N & \text{otherwise.}\end{cases}$$

The factor of two accounts for the negative frequency paired with each positive one, which the Nyquist frequency $k = N/2$ lacks. A cosine of unit amplitude at any $f_k$ thus has $a_k = 1$.

For a band $B$, `band_amplitude` returns the number of bins, the mean amplitude, and the fraction

$$\frac{1}{|B|} \sum_{k \in B} a_k, \qquad \frac{\sum_{k \in B} a_k}{\sum_{k \geq 1} a_k}.$$

The mean depends on the units of the signal, while the fraction does not. Both depend on the preprocessing: removing slow drift, for instance, lowers the denominator of the fraction. A constant series has no amplitude at any positive frequency, and its fraction is undefined.

```qvr
import std.data as D
import std.math as Math

export family BandProblem : Type deriving (Eq)
    constructor InvalidBand : BandProblem
    constructor EmptyBand : BandProblem
    constructor NoPositiveFrequencyAmplitude : BandProblem

export record BandAmplitude {bins : Int, mean : Real, fraction : Real}

export define band_amplitude[n : Nat](
    series : Real[Fin n], spacing : Real, low : Real, high : Real,
) : D.Result[BandProblem, BandAmplitude] !{} =
    let samples = length(series)
    let finite <- Math.finite(spacing)
    if not finite || spacing <= 0.0 || not (low >= 0.0 && high >= low) then
        return D.Err(InvalidBand)
    else
        if samples < 2 then
            return D.Err(EmptyBand)
        else
            let amplitude = abs(dft(series - mean(series)))
            let positive = for k : Fin n. k > 0 && 2 * k <= samples
            let indices = for k : Fin n. k
            let included <- traverse(indices, k -> included_bin(k, samples, spacing, low, high))
            let single = for k : Fin n. select(2 * k == samples, 1.0, 2.0)
            let bins = sum(select(included, 1, 0))
            let total = sum(select(positive, single * amplitude, 0.0))
            let in_band = sum(select(included, single * amplitude, 0.0))
            let valid <- Math.finite(total)
            if bins == 0 then
                return D.Err(EmptyBand)
            else
                if not valid || total <= 0.0 then
                    return D.Err(NoPositiveFrequencyAmplitude)
                else
                    return D.Ok({bins = bins, mean = in_band / (real(bins) * real(samples)), fraction = in_band / total})

define included_bin(k : Int, samples : Int, spacing : Real, low : Real, high : Real) : Bool !{} =
    let frequency = real(k) / (real(samples) * spacing)
    return k > 0 && 2 * k <= samples && low <= frequency && frequency <= high
```

## Example

Four samples at a spacing of one second have the positive frequencies $1/4$ and $1/2$. The series $(3, 0, 1, 0)$ is $1 + \cos(\pi t/2) + \cos(\pi t)$, a constant plus a unit cosine at each, so the band at $1/4$ has mean amplitude 1 and fraction $1/2$.

```qvr
define single_bin() : Bool !{} =
    let band <- band_amplitude[4]([3.0, 0.0, 1.0, 0.0], 1.0, 0.25, 0.25)
    let full_band <- band_amplitude[4]([3.0, 0.0, 1.0, 0.0], 1.0, 0.0, 1.0)
    let empty <- band_amplitude[4]([3.0, 0.0, 1.0, 0.0], 1.0, 0.3, 0.4)
    let constant <- band_amplitude[4]([2.0, 2.0, 2.0, 2.0], 1.0, 0.0, 1.0)
    case (band, full_band, empty, constant)
        (D.Ok(b), D.Ok(a), D.Err(EmptyBand), D.Err(NoPositiveFrequencyAmplitude)) =>
            return b.bins == 1 && a.bins == 2 && abs(b.mean - 1.0) < 1e-12 && abs(b.fraction - 0.5) < 1e-12 && abs(a.mean - 1.0) < 1e-12
        _ =>
            return false

test "interior and Nyquist cosines use their one-sided amplitudes" [numbers=float64] =
    expect single_bin()
```

## References

- Zou, Q.-H., Zhu, C.-Z., Yang, Y., Zuo, X.-N., Long, X.-Y., Cao, Q.-J., Wang, Y.-F., & Zang, Y.-F. (2008). An improved approach to detection of amplitude of low-frequency fluctuation (ALFF) for resting-state fMRI: Fractional ALFF. *Journal of Neuroscience Methods*, 172(1), 137–141. [doi:10.1016/j.jneumeth.2008.04.012](https://doi.org/10.1016/j.jneumeth.2008.04.012)
