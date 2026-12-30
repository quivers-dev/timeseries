---
title: "Nuisance regressors"
description: "Discrete cosine drift columns, expanded head-motion regressors, spike columns for discarded volumes, and cardiac phase for physiological correction."
---

A regression should include columns for variance that has nothing to do with the experiment. The scanner drifts, the head moves, and the heart beats, and a regression can account for such effects by including columns that represent them. This module constructs the usual ones.

## Slow drift

Drift is modeled by the lowest frequencies of a discrete cosine basis. For $n$ volumes, counted from $t = 0$, column $j = 1, \ldots, k$ is

$$\sqrt{\frac{2}{n}}\, \cos\!\Big(\frac{\pi\,(t + \tfrac12)\, j}{n}\Big).$$

The columns are orthonormal and orthogonal to a constant, which the basis omits. Column $j$ completes $j/2$ cycles in the run, so its period is $2 n T_R / j$. Removing periods longer than a cutoff $T_c$ thus requires $k = \lfloor 2 n T_R / T_c \rfloor$ columns, which `cosine_count` computes, up to the $n - 1$ that exist. The cutoff should be well above the period of the experimental design, since the columns would otherwise absorb the effect of interest.

`cosine_count` returns `None` for an empty run or when the repetition time or the cutoff is not positive and finite. `cosine[n, k]` returns `None` when $n = 0$ or $k \geq n$.

```qvr
import std.data as D
import std.math as Math

export define cosine_count[n : Nat](repetition : Real, cutoff : Real) : D.Option[Int] !{} =
    let tr_ok <- Math.finite(repetition)
    let cutoff_ok <- Math.finite(cutoff)
    let indices = for i : Fin n. int(i)
    let samples = length(indices)
    if samples > 0 && tr_ok && cutoff_ok && repetition > 0.0 && cutoff > 0.0 then
        return D.Some(int(min(real(samples - 1), 2.0 * real(samples) * repetition / cutoff)))
    else
        return D.None

export define cosine[n : Nat, k : Nat]() : D.Option[Real[Fin n, Fin k]] !{} =
    let times = for t : Fin n. int(t)
    let basis = for j : Fin k. int(j)
    let samples = length(times)
    if samples > 0 && length(basis) < samples then
        let pi <- Math.pi()
        let scale = sqrt(2.0 / real(samples))
        let columns = for t : Fin n, j : Fin k. scale * cos(pi * (real(int(t)) + 0.5) * (real(int(j)) + 1.0) / real(samples))
        return D.Some(columns)
    else
        return D.None
```

## Head motion and discarded volumes

Realignment estimates six parameters for each volume, three translations and three rotations. `motion_twelve` appends their first differences, with zero for the first volume, and `motion_twenty_four` appends the squares of all twelve. The differences should be computed within a run, so a recording with several runs requires a separate call for each.

The expansion is motivated by the observation of [Friston et al. (1996)](https://doi.org/10.1002/mrm.1910350312) that the signal depends nonlinearly on the current and previous positions of the head. Their expansion uses the six parameters at the current volume, the six at the previous volume, and the squares of both. The twelve linear columns here span the same space as theirs, but the squared differences do not: $(p_t - p_{t-1})^2$ contains the product $p_t\, p_{t-1}$, which is not in the span of $p_t^2$ and $p_{t-1}^2$.

`spikes` gives a column for each listed volume that is one there and zero elsewhere. Each such column fits its volume exactly, which removes that volume from the estimation of every other effect. The function returns `None` when a listed index is not that of a volume.

```qvr
export define motion_twelve[n : Nat](motion : Real[Fin n, Fin 6]) : Real[Fin n, Fin 12] !{} =
    let differences = for t : Fin n, j : Fin 6. motion[t, j] - motion[max(0, int(t) - 1), j]
    return reindex_axis[Fin 12](concat(motion, differences))

export define motion_twenty_four[n : Nat](motion : Real[Fin n, Fin 6]) : Real[Fin n, Fin 24] !{} =
    let twelve <- motion_twelve[n](motion)
    return reindex_axis[Fin 24](concat(twelve, twelve * twelve))

export define spikes[n : Nat, k : Nat](frames : Int[Fin k]) : D.Option[Real[Fin n, Fin k]] !{} =
    let times = for t : Fin n. int(t)
    let valid = sum over j : Fin k. real(frames[j] >= 0 && frames[j] < length(times))
    if valid == real(length(frames)) then
        let columns = for t : Fin n, j : Fin k. real(int(t) == frames[j])
        return D.Some(columns)
    else
        return D.None
```

## Cardiac phase

Pulsation produces effects that depend on when in the cardiac cycle a slice is measured. For a time $t$ between successive R peaks at $a$ and $b$, the phase is ([Glover et al., 2000](https://doi.org/10.1002/1522-2594%28200007%2944:1%3C162::AID-MRM23%3E3.0.CO;2-E))

$$\varphi(t) = 2\pi\, \frac{t - a}{b - a}, \qquad a \leq t < b.$$

Sines and cosines of multiples of $\varphi$ can then serve as regressors. `cardiac_phase` returns `None` for a time outside the half-open interval or when either peak time is not finite.

```qvr
export define cardiac_phase(time : Real, last_peak : Real, next_peak : Real) : D.Option[Real] !{} =
    let last <- Math.finite(last_peak)
    let next <- Math.finite(next_peak)
    if last && next && time >= last_peak && time < next_peak then
        let pi <- Math.pi()
        return D.Some(2.0 * pi * (time - last_peak) / (next_peak - last_peak))
    else
        return D.None
```

## Examples

For 362 volumes at a repetition time of 2 seconds and a cutoff of 128 seconds, $2 \times 362 \times 2/128 = 11.3$, so there are 11 columns. The first test checks this count, that the Gram matrix of the 11 columns is the identity, and that each column sums to zero, with every entry within $10^{-12}$. It also checks that the phase halfway between two peaks is $\pi$.

The second test expands a motion estimate that is the same at every volume. It checks that three entries among the differences and the squared differences are zero and that the square of the first parameter, which is 1, is in column 12. A constant estimate has zero differences in either direction, and so a third test expands the trending estimate $p_{tj} = t\,(j + 1)$ over three volumes. Five of its entries fix the sign of the differences, which are the current volume minus the previous one, their lag, the zero first row and the columns of the squared differences.

```qvr
define nuisance_example() : Bool !{} =
    let count <- cosine_count[362](2.0, 128.0)
    let columns <- cosine[362, 11]()
    let phase <- cardiac_phase(0.5, 0.0, 1.0)
    let pi <- Math.pi()
    case (count, columns, phase)
        (D.Some(k), D.Some(x), D.Some(midpoint)) =>
            let gram = matmul(transpose(x), x)
            let expected = for i : Fin 11, j : Fin 11. real(i == j)
            let means = sum(x, axis=0)
            return k == 11 && max(max(abs(gram - expected))) < 1e-12 && max(abs(means)) < 1e-12 && abs(midpoint - pi) < 1e-12
        _ =>
            return false

define motion_example() : Bool !{} =
    let constant = for t : Fin 3, j : Fin 6. real(int(j)) + 1.0
    let columns <- motion_twenty_four[3](constant)
    return columns[0, 6] == 0.0 && columns[2, 11] == 0.0 && columns[1, 23] == 0.0 && columns[2, 12] == 1.0

test "the high-pass cosines are orthogonal to one another and to the constant" [numbers=float64] =
    expect nuisance_example()

test "a constant motion estimate gives zero differences" [numbers=float64] =
    expect motion_example()

define motion_trend() : Bool !{} =
    let trend = for t : Fin 3, j : Fin 6. real(int(t)) * (real(int(j)) + 1.0)
    let columns <- motion_twenty_four[3](trend)
    return columns[0, 6] == 0.0 && columns[1, 6] == 1.0 && columns[2, 7] == 2.0 && columns[2, 18] == 1.0 && columns[2, 12] == 4.0

test "a trending motion estimate gives backward first differences, zero at the first volume, and their squares" [numbers=float64] =
    expect motion_trend()
```

## References

- Friston, K. J., Williams, S., Howard, R., Frackowiak, R. S. J., & Turner, R. (1996). Movement-related effects in fMRI time-series. *Magnetic Resonance in Medicine*, 35(3), 346–355. [doi:10.1002/mrm.1910350312](https://doi.org/10.1002/mrm.1910350312)
- Glover, G. H., Li, T.-Q., & Ress, D. (2000). Image-based method for retrospective correction of physiological motion effects in fMRI: RETROICOR. *Magnetic Resonance in Medicine*, 44(1), 162–167. [doi:10.1002/1522-2594(200007)44:1<162::AID-MRM23>3.0.CO;2-E](https://doi.org/10.1002/1522-2594%28200007%2944:1%3C162::AID-MRM23%3E3.0.CO;2-E)
