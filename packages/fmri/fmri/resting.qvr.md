# Band amplitude in a regularly sampled series

For $N$ samples separated by $\Delta$, the positive-frequency bins have
frequencies $f_k=k/(N\Delta)$ for $1\leq k\leq\lfloor N/2\rfloor$. We
use the one-sided amplitude $2|X_k|/N$ for an interior bin and
$|X_k|/N$ at the Nyquist bin, which has no separate negative-frequency
counterpart. Here $X_k$ is the unnormalized discrete Fourier transform.
A zero-mean unit cosine on an interior bin then has amplitude one.

The band mean averages the selected bin amplitudes. The fractional
amplitude divides their sum by the sum over all positive-frequency bins.
A constant series has no positive-frequency reference amplitude.
These quantities describe the input series after any detrending,
nuisance regression, and other preprocessing chosen by the caller.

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

## Tests

With four samples and one-second spacing the positive frequencies are
$1/4$ and $1/2$ Hz. The series $(3,0,1,0)$ contains a unit cosine at
each frequency and has a nonzero mean. The quarter-hertz band contains
one bin, with amplitude one and half of the total positive-frequency
amplitude.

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
