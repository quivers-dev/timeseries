---
title: "Phase consistency"
description: "Phase locking value, pairwise phase consistency, and the phase lag index with its weighted form, computed across epochs."
---

Two brain signals are said to be phase-synchronized if the difference between their phases is consistent across repetitions of an event. This module computes four measures of that consistency for one pair of signals at one frequency. They differ in how they treat the number of epochs and in how they treat signals that share a source.

Let $\theta_j$ be the phase difference in epoch $j$, in radians, for $j = 1, \ldots, n$, and let $u_j = e^{i\theta_j}$. The module does not estimate phases or cross-spectra. The caller supplies them.

## Consistency of phase differences

The phase locking value (PLV; [Lachaux et al., 1999](https://doi.org/10.1002/%28SICI%291097-0193%281999%298:4%3C194::AID-HBM4%3E3.0.CO;2-C)) is the length of the mean of these unit vectors,

$$\mathrm{PLV} = \Big| \frac{1}{n} \sum_j u_j \Big|.$$

It is one when every difference is the same, but it is biased upward for small $n$, and with a single epoch it is always one. The pairwise phase consistency (PPC; [Vinck et al., 2010](https://doi.org/10.1016/j.neuroimage.2010.01.073)) removes the bias by averaging the cosine of the angle between the vectors of each pair of distinct epochs,

$$\mathrm{PPC} = \frac{1}{n(n-1)} \sum_{j \neq k} \operatorname{Re}\, u_j \overline{u_k} = \frac{n\,\mathrm{PLV}^2 - 1}{n - 1}.$$

The second form follows from $\sum_{j \neq k} u_j \overline{u_k} = |\sum_j u_j|^2 - n$ and takes time linear in $n$. The expectation of PPC is the square of the PLV in the population, and its value in a sample can be negative.

## Lagged synchronization

Two sensors that record the same source have a phase difference of zero or $\pi$, since an electric or magnetic field reaches both at once. Measures that ignore such differences are thus less sensitive to the mixing of sources. Let $y_j$ be the imaginary part of the cross-spectrum in epoch $j$, which is zero when the phase difference is zero or $\pi$. The phase lag index (PLI; [Stam et al., 2007](https://doi.org/10.1002/hbm.20346)) uses its sign, and the weighted phase lag index (wPLI; [Vinck et al., 2011](https://doi.org/10.1016/j.neuroimage.2011.01.055)) also uses its magnitude,

$$\mathrm{PLI} = \Big| \frac{1}{n} \sum_j \operatorname{sign} y_j \Big|, \qquad \mathrm{wPLI} = \frac{\big| \sum_j y_j \big|}{\sum_j |y_j|}.$$

With the weights, an epoch whose phase difference is near zero, and whose sign is thus easily changed by noise, contributes little.

## The four functions

`plv` and `ppc` take the $n$ phase differences $\theta_j$, and `pli` and `wpli` take the $n$ imaginary parts $y_j$. Each returns one real number. `plv`, `pli` and `wpli` return values in $[0, 1]$, and `ppc` returns a value in $[-1/(n-1), 1]$.

Each function returns `InvalidParameters`, the error of [`electrophysiology.preprocess`](preprocess.qvr.md), where its measure is undefined. `ppc` requires at least two epochs, since it divides by $n(n-1)$. `wpli` requires $\sum_j |y_j|$ to be positive, which fails when every $y_j$ is zero and when there are no epochs. The other two require at least one epoch.

The four measures are instances of one signature, `PairMeasure`. Its one operation, `measure`, takes one real value per epoch, which is a phase difference or an imaginary part, and returns one number or `InvalidParameters`. `PhaseLocking`, `PairwiseConsistency`, `LagIndex` and `WeightedLagIndex` are its instances, and `plv`, `ppc`, `pli` and `wpli` call them.

```qvr
import std.data as D
import std.math as Math
import electrophysiology.preprocess as P

# One number from the per-epoch values of a pair of signals: phase
# differences for the locking measures, imaginary cross-spectra for the lag
# measures.
export signature PairMeasure
    define measure[Epoch : Nat](values : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{}

export module PhaseLocking : PairMeasure
    export define measure[Epoch : Nat](phase : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
        if length(phase) == 0 then
            return D.Err(P.InvalidParameters)
        else
            let average_cos = mean(cos(phase))
            let average_sin = mean(sin(phase))
            return D.Ok(sqrt(average_cos * average_cos + average_sin * average_sin))

export module PairwiseConsistency : PairMeasure
    export define measure[Epoch : Nat](phase : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
        if length(phase) < 2 then
            return D.Err(P.InvalidParameters)
        else
            let cosine = sum(cos(phase))
            let sine = sum(sin(phase))
            let count = sum(0.0 * phase + 1.0)
            return D.Ok((cosine * cosine + sine * sine - count) / (count * (count - 1.0)))

export module LagIndex : PairMeasure
    export define measure[Epoch : Nat](imaginary : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
        if length(imaginary) == 0 then
            return D.Err(P.InvalidParameters)
        else
            return D.Ok(abs(mean(sign(imaginary))))

export module WeightedLagIndex : PairMeasure
    export define measure[Epoch : Nat](imaginary : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
        let weight = sum(abs(imaginary))
        if weight > 0.0 then
            return D.Ok(abs(sum(imaginary)) / weight)
        else
            return D.Err(P.InvalidParameters)

export define plv[Epoch : Nat](phase : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
    PhaseLocking.measure[Epoch](phase)

export define ppc[Epoch : Nat](phase : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
    PairwiseConsistency.measure[Epoch](phase)

export define pli[Epoch : Nat](imaginary : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
    LagIndex.measure[Epoch](imaginary)

export define wpli[Epoch : Nat](imaginary : Real[Fin Epoch]) : D.Result[P.Problem, Real] !{} =
    WeightedLagIndex.measure[Epoch](imaginary)
```

## Example

The phase differences $0$ and $\pi/2$ have PLV $\sqrt{2}/2$ and PPC $0$, since the two vectors are orthogonal. Imaginary parts $(1, -1, 2)$ have PLI $1/3$ and wPLI $2/4$. The first test compares the first three values to within $10^{-12}$ and the wPLI exactly.

These fixtures would detect a missing normalizer in each measure and a missing absolute value in the denominator of the wPLI. They would not detect a missing outer absolute value in the PLI or in the numerator of the wPLI, since the signs and the imaginary parts of this input both have positive sums. The exchange law of the next section would detect either.

With two epochs, the PPC is the cosine of the single difference. The second test thus takes three epochs at the phases $0$, $\pi/2$ and $\pi$, for which the PLV is $1/3$ and the PPC is $-1/3$, a negative value that the PLV cannot take. The third test checks six refusals, which are `ppc` with one epoch and with none, each of `plv`, `pli` and `wpli` with none, and `wpli` with two imaginary parts of zero. It also checks that a single epoch gives a PLV of 1.

```qvr
define measured(result : D.Result[P.Problem, Real]) : Real !{} =
    case result
        D.Ok(value) =>
            return value
        D.Err(_) =>
            let undefined <- Math.nan()
            return undefined

define refused(result : D.Result[P.Problem, Real]) : Bool !{} =
    case result
        D.Err(P.InvalidParameters) =>
            return true
        _ =>
            return false

define phase_fixture() : Bool !{} =
    let locked_result <- plv[2]([0.0, 1.5707963267948966])
    let consistent_result <- ppc[2]([0.0, 1.5707963267948966])
    let lag_result <- pli[3]([1.0, -1.0, 2.0])
    let weighted_result <- wpli[3]([1.0, -1.0, 2.0])
    let locked <- measured(locked_result)
    let consistent <- measured(consistent_result)
    let lag <- measured(lag_result)
    let weighted <- measured(weighted_result)
    return abs(locked - 0.7071067811865476) < 1e-12 && abs(consistent) < 1e-12 && abs(lag - 1.0 / 3.0) < 1e-12 && weighted == 0.5

test "phase and weighted lag measures have the closed-form values" [numbers=float64] =
    expect phase_fixture()

define three_epochs() : Bool !{} =
    let phases = [0.0, 1.5707963267948966, 3.141592653589793]
    let locked_result <- plv[3](phases)
    let consistent_result <- ppc[3](phases)
    let locked <- measured(locked_result)
    let consistent <- measured(consistent_result)
    return abs(locked - 1.0 / 3.0) < 1e-12 && abs(consistent + 1.0 / 3.0) < 1e-12

test "three epochs give the pairwise consistency a negative value" [numbers=float64] =
    expect three_epochs()

define undefined_measures() : Bool !{} =
    let single <- ppc[1]([0.5])
    let none <- ppc[0]([])
    let empty_locking <- plv[0]([])
    let empty_lag <- pli[0]([])
    let empty_weighted <- wpli[0]([])
    let unlagged <- wpli[2]([0.0, 0.0])
    let single_locking <- plv[1]([0.5])
    let one <- measured(single_locking)
    let r1 <- refused(single)
    let r2 <- refused(none)
    let r3 <- refused(empty_locking)
    let r4 <- refused(empty_lag)
    let r5 <- refused(empty_weighted)
    let r6 <- refused(unlagged)
    return r1 && r2 && r3 && r4 && r5 && r6 && abs(one - 1.0) < 1e-12

test "measures without enough epochs or lagged phase are refused" [numbers=float64] =
    expect undefined_measures()
```

## Laws of a pair measure

A measure of the coupling between two signals should not depend on the order in which the epochs were recorded, nor on which signal of the pair is taken first. Exchanging the two signals negates every phase difference and every imaginary part. The property below states both laws once against `PairMeasure`, in `symmetric`, and checks them for the four instances on 40 drawn vectors of four per-epoch values, with the epochs reversed and the values negated, to within $10^{-12}$. It also checks that each value is at most one, and that a measure refuses the reversed and the exchanged values whenever it refuses the original ones.

These two laws hold of any multiple of a measure, and so the property also fixes the scale of each instance through `unit_measure`, which requires a value within $10^{-12}$ of one. Four identical phase differences should give a PLV and a PPC of one. Imaginary parts of one sign should give a PLI and a wPLI of one whatever their sizes, which the property checks with positive parts for the PLI and negative parts for the wPLI.

```qvr
define symmetric[Epoch : Nat](module M : PairMeasure, values : Real[Fin Epoch], reversed : Real[Fin Epoch]) : Bool !{} =
    let forward <- M.measure[Epoch](values)
    let backward <- M.measure[Epoch](reversed)
    let exchanged <- M.measure[Epoch](0.0 - values)
    case (forward, backward, exchanged)
        (D.Ok(a), D.Ok(b), D.Ok(c)) =>
            return abs(a - b) <= 1e-12 && abs(a - c) <= 1e-12 && a <= 1.0 + 1e-12
        (D.Err(_), D.Err(_), D.Err(_)) =>
            return true
        _ =>
            return false

define pair_laws(values : Real[Fin 4]) : Bool !{} =
    let reversed = [values[3], values[2], values[1], values[0]]
    let locking <- symmetric[4](PhaseLocking, values, reversed)
    let consistency <- symmetric[4](PairwiseConsistency, values, reversed)
    let lag <- symmetric[4](LagIndex, values, reversed)
    let weighted <- symmetric[4](WeightedLagIndex, values, reversed)
    let perfect <- perfectly_coupled(values)
    return locking && consistency && lag && weighted && perfect

# The law that pins each instance to its scale: a coupling with no spread
# measures one. Identical phase differences give a phase-locking value and a
# pairwise consistency of one, and imaginary parts of one sign give lag
# indices of one, whatever their sizes.
define unit_measure[Epoch : Nat](module M : PairMeasure, values : Real[Fin Epoch]) : Bool !{} =
    let found <- M.measure[Epoch](values)
    case found
        D.Ok(value) =>
            return abs(value - 1.0) <= 1e-12
        D.Err(_) =>
            return false

define perfectly_coupled(values : Real[Fin 4]) : Bool !{} =
    let same = 0.0 * values + values[0]
    let one_sign = abs(values) + 0.5
    let locking <- unit_measure[4](PhaseLocking, same)
    let consistency <- unit_measure[4](PairwiseConsistency, same)
    let lag <- unit_measure[4](LagIndex, one_sign)
    let weighted <- unit_measure[4](WeightedLagIndex, 0.0 - one_sign)
    return locking && consistency && lag && weighted

property "every pair measure ignores the order of epochs and of the two signals, and measures one for a coupling with no spread" [numbers=float64, cases=40, seed=73, size=3] forall (values : Real[Fin 4]) =
    expect pair_laws(values)
```


## References

- Lachaux, J.-P., Rodriguez, E., Martinerie, J., & Varela, F. J. (1999). Measuring phase synchrony in brain signals. *Human Brain Mapping*, 8(4), 194–208. [doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C](https://doi.org/10.1002/%28SICI%291097-0193%281999%298:4%3C194::AID-HBM4%3E3.0.CO;2-C)
- Stam, C. J., Nolte, G., & Daffertshofer, A. (2007). Phase lag index: Assessment of functional connectivity from multi channel EEG and MEG with diminished bias from common sources. *Human Brain Mapping*, 28(11), 1178–1193. [doi:10.1002/hbm.20346](https://doi.org/10.1002/hbm.20346)
- Vinck, M., Oostenveld, R., van Wingerden, M., Battaglia, F., & Pennartz, C. M. A. (2011). An improved index of phase-synchronization for electrophysiological data in the presence of volume-conduction, noise and sample-size bias. *NeuroImage*, 55(4), 1548–1565. [doi:10.1016/j.neuroimage.2011.01.055](https://doi.org/10.1016/j.neuroimage.2011.01.055)
- Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. A. (2010). The pairwise phase consistency: A bias-free measure of rhythmic neuronal synchronization. *NeuroImage*, 51(1), 112–122. [doi:10.1016/j.neuroimage.2010.01.073](https://doi.org/10.1016/j.neuroimage.2010.01.073)
